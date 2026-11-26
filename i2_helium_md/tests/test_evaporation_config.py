"""Tests for the Tier-2 Phase-B evaporation-channel config-load guard (Slice Q).

``check_evaporation_config`` mirrors the sibling Phase-A/B guards:

* an ``evap_rrk_dof`` ``s >= 1`` load check (the divergent-rate regime is refused),
  applied **only when the override is set** (``None`` -> per-``n`` ``effective_dof``);

The ``NU_EVAP_PER_PS = 2.42`` constants anchor exists and is the default for
``evap_rate_prefactor_per_ps``.
"""

from __future__ import annotations

import warnings

import pytest

from i2_helium_md.config import SimConfig, check_evaporation_config
from i2_helium_md.physics.constants import NU_EVAP_PER_PS


class TestConstantsAnchor:
    def test_nu_anchor_value(self):
        assert NU_EVAP_PER_PS == 2.42

    def test_default_prefactor_is_the_anchor(self):
        assert SimConfig().evap_rate_prefactor_per_ps == NU_EVAP_PER_PS


class TestDefaults:
    def test_default_evap_surface_is_inert(self):
        cfg = SimConfig()
        assert cfg.evap_rate_prefactor_per_ps == NU_EVAP_PER_PS
        assert cfg.evap_rrk_dof is None
        check_evaporation_config(cfg)     # does not raise
        cfg.validate()                    # wired into validate()


class TestDofGuard:
    def test_none_is_noop(self):
        check_evaporation_config(SimConfig(evap_rrk_dof=None))

    @pytest.mark.parametrize("s", [1.0, 1.5, 4.0, 60.0])
    def test_dof_at_or_above_one_accepted(self, s):
        check_evaporation_config(SimConfig(evap_rrk_dof=s))

    @pytest.mark.parametrize("s", [0.0, 0.5, -1.0])
    def test_dof_below_one_rejected(self, s):
        with pytest.raises(ValueError, match="evap_rrk_dof"):
            check_evaporation_config(SimConfig(evap_rrk_dof=s))

    def test_reject_propagates_through_validate(self):
        with pytest.raises(ValueError, match="evap_rrk_dof"):
            SimConfig(evap_rrk_dof=0.5).validate()


