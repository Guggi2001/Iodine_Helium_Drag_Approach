"""``scripts/gen_custom_run.py``: the settings block builds the intended ``SimConfig``.

Only config building and the order of the run step are tested (no MD runs: the
run, the summary and the scoring are patched in :class:`TestRunStep`).
Comparisons are exact: every value is copied from a preset or a setting, nothing
is integrated.

The tests never read the USER SETTINGS block: a user edits it to run their own
case, and the tests must not change with that. They build from :func:`_defaults`,
the documented defaults, and check :func:`gcr.settings_from_module` with the block
patched to those defaults.
"""

from __future__ import annotations

import dataclasses

import pytest

from i2_helium_md.config import CUSTOM_DRAG_BUNDLE, SimConfig
from i2_helium_md.presets import RUNS_ROOT, drag_CC, drag_LQ
from scripts.common import custom_law
from tests.test_drag_config import validate_silently
from scripts import gen_custom_run as gcr

_FIELDS = {f.name for f in dataclasses.fields(SimConfig)}


def _defaults():
    """The documented defaults (docs/custom_run.md), as ``build_custom_cfg`` arguments."""
    field_values = {field: None for field in gcr.SETTING_FIELDS.values()}
    field_values["num_molecules"] = 500
    return dict(base_law="LQ", coeff_overrides={}, drag_form=None, drag_coeffs=None,
                birth_energy_eV=None, field_values=field_values, overrides={})


def _build(**kw):
    """``build_custom_cfg`` with the defaults, then ``kw``."""
    return gcr.build_custom_cfg(**{**_defaults(), **kw})


@pytest.fixture
def block_at_defaults(monkeypatch):
    """The USER SETTINGS block patched to the documented defaults."""
    d = _defaults()
    for name, field in gcr.SETTING_FIELDS.items():
        monkeypatch.setattr(gcr, name, d["field_values"][field])
    for name, key in (("BASE_LAW", "base_law"),
                      ("COEFF_OVERRIDES", "coeff_overrides"), ("DRAG_FORM", "drag_form"),
                      ("DRAG_COEFFS", "drag_coeffs"), ("BIRTH_ENERGY_EV", "birth_energy_eV"),
                      ("OVERRIDES", "overrides")):
        monkeypatch.setattr(gcr, name, d[key])


def test_every_named_setting_is_a_module_constant_and_a_simconfig_field():
    for name, field in gcr.SETTING_FIELDS.items():
        assert hasattr(gcr, name), name
        assert field in _FIELDS, (name, field)


def test_defaults_are_lq_s1_at_n500():
    assert _build() == drag_LQ("s1", num_molecules=500)


def test_the_block_is_read_into_the_build_arguments(block_at_defaults):
    assert gcr.settings_from_module(run_size="quick") == _defaults()


def test_smoke_size_is_20_molecules_over_1_ps(block_at_defaults):
    values = gcr.settings_from_module(run_size="smoke")["field_values"]
    assert (values["num_molecules"], values["ion_simulation_time"]) == (20, 1.0)


def test_unknown_run_size_is_refused():
    with pytest.raises(ValueError, match="RUN_SIZE"):
        gcr.settings_from_module(run_size="huge")


def test_other_base_law():
    assert _build(base_law="CC") == drag_CC("s1", num_molecules=500)


class TestCustomLaw:
    def test_hand_made_law_is_labelled_custom_and_unstamped(self):
        cfg = _build(drag_form="linear_cubic",
                     drag_coeffs={"a": 5.0, "b": 1.0})
        c = cfg.drag_coefficients
        assert (cfg.drag_form, c.form, dict(c.coefficients)) == (
            "linear_cubic", "linear_cubic", {"a": 5.0, "b": 1.0})
        assert cfg.drag_bundle == CUSTOM_DRAG_BUNDLE
        assert c.bundle_id is None
        assert c.effective_binding_energy_I_ion_eV is None
        assert c.extraction_gate_steepness_angstrom is None
        assert cfg.allow_unvalidated_binding_pairing
        assert cfg.allow_inconsistent_gate_pairing
        validate_silently(cfg)

    def test_rest_of_the_model_is_the_base_law(self):
        cfg = _build(drag_form="linear_cubic",
                     drag_coeffs={"a": 5.0, "b": 1.0})
        base = drag_LQ("s1", num_molecules=500)
        changed = {name for name, _, _ in gcr.changed_fields(base, cfg)}
        assert changed == {"drag_form", "drag_coefficients", "drag_bundle",
                           "allow_unvalidated_binding_pairing",
                           "allow_inconsistent_gate_pairing"}

    def test_coefficient_overrides_make_a_custom_law_of_the_base_form(self):
        lq = drag_LQ("s1").drag_coefficients
        cfg = _build(coeff_overrides={"c": 2.0})
        assert cfg.drag_form == "linear_quadratic"
        assert dict(cfg.drag_coefficients.coefficients) == {
            "a": lq.coefficients["a"], "c": 2.0}
        assert cfg.drag_bundle == CUSTOM_DRAG_BUNDLE

    def test_unknown_coefficient_key_is_refused(self):
        with pytest.raises(ValueError, match="'b'"):
            _build(coeff_overrides={"b": 1.0})

    def test_missing_coefficient_is_refused(self):
        with pytest.raises(ValueError):
            _build(drag_form="linear_cubic", drag_coeffs={"a": 5.0})

    def test_unknown_form_is_refused(self):
        with pytest.raises(ValueError, match="DRAG_FORM"):
            _build(drag_form="quartic", drag_coeffs={"a": 1.0})

    def test_own_form_and_coefficient_overrides_together_are_refused(self):
        with pytest.raises(ValueError, match="DRAG_FORM.*COEFF_OVERRIDES.*not both"):
            _build(drag_form="linear_cubic", drag_coeffs={"a": 5.0, "b": 1.0},
                   coeff_overrides={"c": 2.0})

    def test_coefficients_without_a_form_are_refused(self):
        with pytest.raises(ValueError, match="DRAG_COEFFS.*DRAG_FORM"):
            _build(drag_coeffs={"a": 5.0, "b": 1.0})

    def test_unknown_base_law_is_refused(self):
        with pytest.raises(ValueError, match="BASE_LAW"):
            _build(base_law="not_a_law")


class TestNamedSettings:
    def test_birth_energy_sets_the_partition_fraction(self):
        cfg = _build(birth_energy_eV=0.5)
        assert cfg.internal_energy_partition_fraction == 0.5 / cfg.coulomb_available_eV

    def test_fixed_mass_runs_at_the_initial_mass_without_detection(self):
        cfg = _build(field_values={**_defaults()["field_values"],
                                   "mass_scenario": "fixed", "mass_initial_amu": 300.0})
        assert cfg.m_eff_amu == cfg.mass_initial_amu == 300.0
        defaults = SimConfig()
        for field in ("initial_shell_model", "internal_energy_partition_law",
                      "self_bound_gate_release", "detection_stage_enabled",
                      "detection_coulomb_closure"):
            assert getattr(cfg, field) == getattr(defaults, field), field
        validate_silently(cfg)

    def test_detection_off_resets_the_coulomb_closure(self):
        cfg = _build(field_values={**_defaults()["field_values"],
                                   "detection_stage_enabled": False})
        assert cfg.detection_coulomb_closure == SimConfig().detection_coulomb_closure
        assert cfg.mass_scenario == "biphasic"
        validate_silently(cfg)

    def test_an_explicit_contradiction_still_fails(self):
        cfg = _build(field_values={**_defaults()["field_values"],
                                   "mass_scenario": "fixed", "detection_stage_enabled": True})
        with pytest.raises(ValueError, match="detection_stage_enabled"):
            cfg.validate()

    def test_changed_gate_on_a_thesis_law_is_accepted(self):
        cfg = _build(field_values={**_defaults()["field_values"],
                                   "drag_gate_steepness": 5.0})
        assert cfg.drag_bundle == "LQ"
        assert cfg.allow_inconsistent_gate_pairing
        assert not cfg.allow_unvalidated_binding_pairing
        validate_silently(cfg)

    def test_changed_binding_on_a_thesis_law_is_accepted(self):
        cfg = _build(field_values={**_defaults()["field_values"],
                                   "binding_energy_I_ion_eV": 0.2})
        assert cfg.allow_unvalidated_binding_pairing
        assert not cfg.allow_inconsistent_gate_pairing
        validate_silently(cfg)


class TestOverrides:
    def test_any_other_field(self):
        assert _build(overrides={"E_coulomb_scale": 0.9}).E_coulomb_scale == 0.9

    def test_unknown_field_is_refused(self):
        with pytest.raises(ValueError, match="not_a_field"):
            _build(overrides={"not_a_field": 1})

    def test_a_named_setting_is_refused_in_overrides(self):
        with pytest.raises(ValueError, match="NUM_MOLECULES"):
            _build(overrides={"num_molecules": 7})

    def test_ungated_cooling_is_refused_with_detection(self):
        # The detection handover guard can never pass under 'none'
        # (simulation/detection_stage.py), so the run would fail late.
        with pytest.raises(ValueError, match="cooling_spatial_gate='none'.*DETECTION_ENABLED"):
            _build(overrides={"cooling_spatial_gate": "none"})

    def test_ungated_cooling_is_accepted_without_detection(self):
        cfg = _build(field_values={**_defaults()["field_values"],
                                   "detection_stage_enabled": False},
                     overrides={"cooling_spatial_gate": "none"})
        assert cfg.cooling_spatial_gate == "none"
        validate_silently(cfg)


class TestRunDir:
    def test_custom_and_smoke_roots(self):
        assert gcr.run_dir_for("my_run", smoke=False) == RUNS_ROOT / "custom" / "my_run"
        assert gcr.run_dir_for("my_run", smoke=True) == (
            RUNS_ROOT / "smoke" / "custom" / "my_run")

    @pytest.mark.parametrize("name", ["", "a/b", "a\\b", ".."])
    def test_bad_names_are_refused(self, name):
        with pytest.raises(ValueError, match="RUN_NAME"):
            gcr.run_dir_for(name, smoke=False)


class TestAcceptedPairings:
    """The pairings a run accepts: listed in the script's one line, and silent."""

    def test_default_lq_accepts_only_the_mass_pairing(self):
        cfg = _build()
        assert custom_law.accepted_pairings(cfg) == ("mass",)

    def test_custom_law_accepts_all_three(self):
        cfg = _build(coeff_overrides={"c": 2.0})
        assert custom_law.accepted_pairings(cfg) == ("mass", "binding", "gate")

    def test_a_consistent_pairing_is_not_listed_although_its_flag_is_set(self):
        # A custom law under fixed mass is extracted at the run's own mass, so the
        # mass pairing holds; the preset's mass flag stays set but is not needed.
        field_values = {**_defaults()["field_values"], "mass_scenario": "fixed"}
        cfg = _build(coeff_overrides={"c": 2.0}, field_values=field_values)
        assert cfg.allow_inconsistent_mass_pairing
        assert custom_law.accepted_pairings(cfg) == ("binding", "gate")

    @pytest.mark.parametrize("kw", [
        dict(coeff_overrides={"c": 2.0}),
        dict(base_law="CC"),
        dict(),
    ])
    def test_each_listed_pairing_is_refused_with_its_flag_off(self, kw):
        cfg = _build(**kw)
        for label in custom_law.accepted_pairings(cfg):
            flag = custom_law._PAIRING_FLAGS[label]
            with pytest.raises(ValueError, match=flag):
                dataclasses.replace(cfg, **{flag: False}).validate()

    @pytest.mark.parametrize("kw", [
        dict(coeff_overrides={"c": 2.0}),
        dict(drag_form="capped_cubic",
             drag_coeffs={"b": 2.0, "v_c": 5.0, "p_tail": -1.0}),
        dict(base_law="CC"),
    ])
    def test_an_accepted_pairing_validates_without_a_warning(self, kw):
        cfg = _build(**kw)
        assert custom_law.accepted_pairings(cfg)
        validate_silently(cfg)


class TestRunnable:
    """The checks ``main`` makes before a run, with a message naming the setting."""

    def test_default_size_runs_with_detection(self):
        gcr.check_runnable(_build(), smoke=False)

    def test_another_window_with_detection_names_the_setting(self):
        values = {**_defaults()["field_values"], "ion_simulation_time": 300.0}
        with pytest.raises(ValueError, match="ION_TIME_PS.*DETECTION_ENABLED"):
            gcr.check_runnable(_build(field_values=values), smoke=False)

    def test_another_window_without_detection_runs(self):
        values = {**_defaults()["field_values"],
                  "ion_simulation_time": 300.0, "detection_stage_enabled": False}
        gcr.check_runnable(_build(field_values=values), smoke=False)

    def test_smoke_skips_the_window_check(self):
        cfg = _build(field_values={**_defaults()["field_values"], **gcr.SMOKE_FIELDS})
        gcr.check_runnable(cfg, smoke=True)


@pytest.mark.parametrize("n", [2.5, 500.0, "500", True])
def test_ensemble_size_must_be_a_whole_number(n):
    values = {**_defaults()["field_values"], "num_molecules": n}
    with pytest.raises(ValueError, match="NUM_MOLECULES must be a whole number"):
        _build(field_values=values)


@pytest.mark.parametrize("n", [1, 37, 6000])
def test_any_whole_ensemble_size_is_accepted(n):
    values = {**_defaults()["field_values"], "num_molecules": n}
    assert _build(field_values=values).num_molecules == n


class TestRunStep:
    """After the run: the detection summary, then ``scores.csv`` in the run folder."""

    @pytest.fixture
    def patched(self, monkeypatch):
        from i2_helium_md.postprocess.scoring import battery_score
        from i2_helium_md.simulation import battery
        from scripts.post_processing.diagnostics import plot_detection_summary

        calls = []
        monkeypatch.setattr(battery, "run_member",
                            lambda cfg, run_dir, *, smoke: calls.append("run"))
        monkeypatch.setattr(battery, "run_neutral_and_ion",
                            lambda cfg, run_dir: calls.append("run"))
        monkeypatch.setattr(plot_detection_summary, "main",
                            lambda run_dir: calls.append("summary") or 0)

        def score(run_dir, label):
            calls.append("score")
            return {**dict.fromkeys(battery_score.SUMMARY_COLUMNS, 0.5), "label": label,
                    "container": run_dir.name, "extra": 1}

        monkeypatch.setattr(battery_score, "score_pool", score)
        return calls

    def test_scores_follow_the_summary(self, patched, tmp_path, capsys):
        import csv

        run_dir = tmp_path / "my_run"
        assert gcr._run(_build(), run_dir, smoke=False) == 0
        assert patched == ["run", "summary", "score"]
        with open(run_dir / "scores.csv", newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        assert [(r["label"], r["container"], r["extra"]) for r in rows] == [
            ("my_run", "my_run", "1")]
        out = capsys.readouterr().out
        assert "midHot" in out and "KE1_mean" in out and "scores.csv" in out
        assert "extra" not in out   # only the main values are printed

    def test_a_smoke_run_is_not_scored(self, patched, tmp_path):
        assert gcr._run(_build(), tmp_path / "s", smoke=True) == 0
        assert patched == ["run"]
        assert not (tmp_path / "s" / "scores.csv").exists()

    def test_a_run_without_detection_is_not_scored(self, patched, tmp_path):
        cfg = _build(field_values={**_defaults()["field_values"],
                                   "detection_stage_enabled": False})
        assert gcr._run(cfg, tmp_path / "d", smoke=False) == 0
        assert patched == ["run"]
        assert not (tmp_path / "d" / "scores.csv").exists()
