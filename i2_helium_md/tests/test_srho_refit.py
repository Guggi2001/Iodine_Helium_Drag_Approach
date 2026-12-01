"""THESIS_FINAL_GOALS.md G4 (tag thesis-final): Calibration refit surface at the sourced density width.

Covers the stamp-refit code changes, all without production MD:

1. gate pass-through into the extraction setup (``build_case_setup(cfg_overrides=)``);
2. the escape criterion reads the *potential* width, not the drag-gate width;
3. the loader round-trips stamped bundles (the shared-fit writer and its
   variants were removed in handover P5);
5. the §6.5.2 gate<->bundle guard and the bundle-id guard at config load;
6. the ``drag_bundle`` selector: catalog <-> config enum identity,
   ``build_drag_cfg`` brings a stamped bundle's gate along, export folders.
"""

import json
from pathlib import Path

import numpy as np
import pytest

from i2_helium_md import SimConfig, single_pulse_N2000_drag
from i2_helium_md import config as config_mod
from i2_helium_md import presets as presets_mod
from tests.test_drag_defaults import drag_cfg as _legacy_drag_cfg
from i2_helium_md.config import drag_gate_steepness
from i2_helium_md.extraction.trajectory_matching import (
    CaseSetup,
    build_case_setup,
    evaluate_form_objective,
)
from i2_helium_md.physics.drag import DragCoefficients
from i2_helium_md.presets import (
    DRAG_BUNDLE_CATALOG,
    load_drag_bundle,
    resolve_drag_bundle_dir,
)

from .test_extraction_trajectory_matching import (  # type: ignore
    _TRUE,
    _make_stub_run_fn,
)


def _evaluate(setup, run_fn):
    """The linear_cubic objective at the stub optimum ``_TRUE``."""
    return evaluate_form_objective("linear_cubic", {"a": _TRUE[0], "b": _TRUE[1]},
                                   _TRUE[2], setup, run_fn=run_fn)

_M_EFF = 202.953908
_GATE_3P5 = {"drag_spatial_gate": "erf_independent", "drag_gate_steepness": 3.5}


@pytest.fixture
def grid():
    t_grid = np.linspace(2.0, 12.0, 50)
    return t_grid, np.full(50, 3.5)


def _setup(cfg_base, t_grid, ref_speed, case="18A"):
    return CaseSetup(
        case=case, cfg_base=cfg_base, neutral=case,
        t_ref_ps=t_grid, ref_speed_Aps=ref_speed,
        window=(float(t_grid[0]), float(t_grid[-1])),
        a0=_TRUE[0], b0=_TRUE[1], reference_path=Path(f"synthetic_{case}.csv"),
    )


def _stamped_coeffs(**kw) -> DragCoefficients:
    base = dict(
        form="linear_cubic", coefficients={"a": 0.0, "b": 2.5},
        extraction_mass_model="constant", extraction_mass_amu=_M_EFF,
        extraction_method="trajectory_matching",
        effective_binding_energy_I_ion_eV=0.1,
    )
    base.update(kw)
    return DragCoefficients(**base)


def _drag_cfg(coeffs, **kw) -> SimConfig:
    return _legacy_drag_cfg(
        drag_form="linear_cubic", drag_coefficients=coeffs,
        binding_energy_I_ion_eV=coeffs.effective_binding_energy_I_ion_eV, **kw,
    )


# ---------------------------------------------------------------------------
# 1. Gate pass-through (real neutral stage, tiny N)
# ---------------------------------------------------------------------------
class TestGatePassThrough:
    def test_default_is_the_preset_and_overrides_reach_cfg_base(self):
        plain = build_case_setup("9A", num_molecules=2, ion_time_ps=20.0)
        gated = build_case_setup(
            "9A", num_molecules=2, ion_time_ps=20.0, cfg_overrides=_GATE_3P5,
        )
        # Default: cfg_base is the drag preset unchanged.
        preset = single_pulse_N2000_drag(
            num_molecules=2, ion_simulation_time=20.0, dt_ion=0.01, seed=20260604,
        )
        assert plain.cfg_base == preset
        # Overrides reach cfg_base; the potential width is untouched.
        assert drag_gate_steepness(gated.cfg_base) == 3.5
        assert gated.cfg_base.potential_steepness == preset.potential_steepness
        # The placeholder bundle is re-stamped so the gate guard accepts it.
        assert (gated.cfg_base.drag_coefficients.extraction_gate_steepness_angstrom
                == 3.5)
        # The gate is an ion-stage quantity: the neutral stage is identical.
        import dataclasses

        compared = 0
        for f in dataclasses.fields(plain.neutral):
            a, b = getattr(plain.neutral, f.name), getattr(gated.neutral, f.name)
            if isinstance(a, np.ndarray):
                np.testing.assert_array_equal(a, b, err_msg=f.name)
                compared += 1
            else:
                assert a == b, f.name
        assert compared >= 2

    def test_mass_override_restamps_placeholder_and_keeps_neutral(self):
        """Extraction mass: an m_eff override validates (placeholder re-stamped) and is ion-stage only."""
        m21 = 126.90 + 21 * 4.0026
        gated = build_case_setup(
            "9A", num_molecules=2, ion_time_ps=20.0, cfg_overrides=_GATE_3P5,
        )
        heavy = build_case_setup(
            "9A", num_molecules=2, ion_time_ps=20.0,
            cfg_overrides={**_GATE_3P5, "m_eff_amu": m21, "mass_initial_amu": m21},
        )
        assert heavy.cfg_base.m_eff_amu == m21
        assert heavy.cfg_base.drag_coefficients.extraction_mass_amu == m21
        # Default mass: the restamp is the identity on the placeholder.
        assert (gated.cfg_base.drag_coefficients.extraction_mass_amu
                == gated.cfg_base.m_eff_amu)
        np.testing.assert_array_equal(gated.neutral.positions_x, heavy.neutral.positions_x)


# ---------------------------------------------------------------------------
# 2. Escape criterion on the potential width
# ---------------------------------------------------------------------------
class TestEscapeOnPotentialWidth:
    def test_ion_outside_sharp_density_gate_but_inside_well_is_not_escaped(
        self, grid,
    ):
        # The stub parks escaped ions at depth 3*drag_gate_steepness: 10.5 A at
        # a 3.5 A gate -- outside the density gate, inside 2*14.2 A of well.
        t_grid, ref = grid
        setup = _setup(_legacy_drag_cfg(**_GATE_3P5), t_grid, ref)
        res = _evaluate(setup, _make_stub_run_fn(t_grid, ref))
        assert res.escape_fraction == 0.0
        assert res.penalty_Aps > 0.0

    def test_legacy_gate_unchanged(self, grid):
        t_grid, ref = grid
        setup = _setup(_legacy_drag_cfg(), t_grid, ref)
        res = _evaluate(setup, _make_stub_run_fn(t_grid, ref))
        assert res.escape_fraction == 1.0

    def test_candidate_bundle_stamped_with_run_gate(self, grid):
        t_grid, ref = grid
        seen = {}
        stub = _make_stub_run_fn(t_grid, ref)

        def run_fn(cfg, neutral):
            seen["stamp"] = cfg.drag_coefficients.extraction_gate_steepness_angstrom
            return stub(cfg, neutral)

        _evaluate(_setup(_legacy_drag_cfg(**_GATE_3P5), t_grid, ref), run_fn)
        assert seen["stamp"] == 3.5


# ---------------------------------------------------------------------------
# 3. Bundle stamps: the loader
# ---------------------------------------------------------------------------
class TestBundleStamps:
    def test_legacy_bundle_loads_unstamped(self):
        coeffs = load_drag_bundle("CC", expected_m_eff_amu=_M_EFF)
        assert coeffs.extraction_gate_steepness_angstrom is None
        assert coeffs.bundle_id is None

    @pytest.mark.parametrize("bad", [0.0, -1.0])
    def test_non_positive_gate_stamp_refused(self, bad):
        with pytest.raises(ValueError, match="extraction_gate_steepness"):
            _stamped_coeffs(extraction_gate_steepness_angstrom=bad)

    def test_empty_bundle_id_refused(self):
        with pytest.raises(ValueError, match="bundle_id"):
            _stamped_coeffs(bundle_id="")


# ---------------------------------------------------------------------------
# 5. Config-load guards
# ---------------------------------------------------------------------------
class TestGateGuard:
    def test_legacy_bundle_at_legacy_gate_passes(self):
        single_pulse_N2000_drag(num_molecules=2).validate()

    def test_legacy_bundle_reads_as_14p2_and_refuses_3p5(self):
        cfg = single_pulse_N2000_drag(num_molecules=2, **_GATE_3P5)
        with pytest.raises(ValueError, match="6.5.2"):
            cfg.validate()

    def test_hatch_downgrades_to_warning(self):
        cfg = single_pulse_N2000_drag(
            num_molecules=2, allow_inconsistent_gate_pairing=True, **_GATE_3P5,
        )
        with pytest.warns(RuntimeWarning, match="6.5.2"):
            cfg.validate()

    def test_matching_stamp_passes_and_mismatch_refused(self):
        coeffs = _stamped_coeffs(extraction_gate_steepness_angstrom=3.5)
        _drag_cfg(coeffs, **_GATE_3P5).validate()
        with pytest.raises(ValueError, match="6.5.2"):
            _drag_cfg(coeffs).validate()  # default gate resolves to 14.2

    def test_resolver_reexported_from_ion(self):
        from i2_helium_md.simulation import ion

        assert ion.drag_gate_steepness is config_mod.drag_gate_steepness


class TestBundleIdGuard:
    def test_matching_id_passes(self):
        coeffs = _stamped_coeffs(extraction_gate_steepness_angstrom=3.5,
                                 bundle_id="LQ")
        _drag_cfg(coeffs, drag_bundle="LQ", **_GATE_3P5).validate()

    def test_mismatched_id_refused(self):
        coeffs = _stamped_coeffs(extraction_gate_steepness_angstrom=3.5,
                                 bundle_id="LQ")
        with pytest.raises(ValueError, match="bundle_id"):
            _drag_cfg(coeffs, **_GATE_3P5).validate()  # drag_bundle = legacy default

    def test_unstamped_coefficients_with_new_selector_refused(self):
        with pytest.raises(ValueError, match="no bundle_id stamp"):
            _drag_cfg(_stamped_coeffs(), drag_bundle="LQ").validate()

    def test_unknown_selector_refused_even_without_drag(self):
        with pytest.raises(ValueError, match="drag_bundle"):
            SimConfig(drag_bundle="nope").validate()


# ---------------------------------------------------------------------------
# 6. Selector resolution
# ---------------------------------------------------------------------------
class TestSelector:
    def test_catalog_matches_config_enum(self):
        assert set(DRAG_BUNDLE_CATALOG) == set(config_mod._DRAG_BUNDLES)
        assert "CC" in config_mod._UNSTAMPED_LEGACY_DRAG_BUNDLES

    @pytest.mark.parametrize("bundle_id", sorted(DRAG_BUNDLE_CATALOG))
    def test_every_id_resolves_to_a_bundle(self, bundle_id):
        assert (resolve_drag_bundle_dir(bundle_id) / "fit_parameters.json").is_file()

    def test_unknown_id_refused(self):
        with pytest.raises(ValueError, match="drag bundle"):
            resolve_drag_bundle_dir("nope")

    def _write_stamped_bundle(self, root: Path, bundle_id: str, stamp_id: str):
        legacy = json.loads(
            (presets_mod.REFERENCE_DRAG_ROOT / DRAG_BUNDLE_CATALOG["CC"]
             / "fit_parameters.json").read_text(encoding="utf-8")
        )
        legacy.update(drag_gate_steepness_angstrom=3.5, bundle_id=stamp_id)
        out = root / DRAG_BUNDLE_CATALOG[bundle_id]
        out.mkdir(parents=True)
        (out / "fit_parameters.json").write_text(json.dumps(legacy), encoding="utf-8")

    def test_build_drag_cfg_brings_the_stamped_gate(self, tmp_path, monkeypatch):
        from scripts.common.calibration_runs import build_drag_cfg

        bid = "LQ"
        self._write_stamped_bundle(tmp_path, bid, bid)
        monkeypatch.setattr(presets_mod, "REFERENCE_DRAG_ROOT", tmp_path)
        cfg = build_drag_cfg("9A", bid, num_molecules=2, ion_time_ps=1.0,
                             dt_ion_ps=0.01, seed=1)
        assert cfg.drag_bundle == bid
        assert cfg.drag_spatial_gate == "erf_independent"
        assert drag_gate_steepness(cfg) == 3.5
        assert cfg.potential_steepness == 14.2
        cfg.validate()

    def test_build_drag_cfg_legacy_unchanged(self):
        from scripts.common.calibration_runs import build_drag_cfg

        cfg = build_drag_cfg("9A", "CC", num_molecules=2,
                             ion_time_ps=1.0, dt_ion_ps=0.01, seed=1)
        assert cfg.drag_bundle == "CC"
        assert cfg.drag_spatial_gate == "density_proportional"   # the legacy CC gate
        cfg.validate()

    def test_misplaced_bundle_refused(self, tmp_path, monkeypatch):
        self._write_stamped_bundle(tmp_path, "LQ",
                                   "LQ_eff")
        monkeypatch.setattr(presets_mod, "REFERENCE_DRAG_ROOT", tmp_path)
        with pytest.raises(ValueError, match="stamped"):
            load_drag_bundle("LQ", expected_m_eff_amu=_M_EFF)
