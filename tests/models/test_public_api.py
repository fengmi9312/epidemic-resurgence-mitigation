"""Tests for the intentionally narrow public model surface."""

from __future__ import annotations

from importlib.util import find_spec

import src.data_loaders as data_loaders
import src.models as models
from src.models._mixins.age_region_contacts import AgeRegionContactsMixin
from src.models._mixins.closure import AgeRegionClosureMixin
from src.models._mixins.dynamics import EpidemicDynamicsMixin
from src.models._mixins.prevaccination import PrevaccinationMixin
from src.models._mixins.screening import ScreeningMixin


def test_public_models_are_parallel_age_region_npi_models():
    """The package exposes one explicit model for each active NPI family."""
    assert models.__all__ == ["AgeRegionClosureModel", "AgeRegionScreeningModel", "CLOSURE_SETTINGS"]
    assert models.CLOSURE_SETTINGS == ("home", "school", "work", "other")
    assert models.AgeRegionClosureModel.__name__ == "AgeRegionClosureModel"
    assert models.AgeRegionScreeningModel.__name__ == "AgeRegionScreeningModel"
    assert not {name for name in vars(models) if name.startswith("nm_sir")}


def test_age_region_closure_model_composes_its_four_focused_mixins():
    """The closure model contains no screening control surface."""
    for mixin in (AgeRegionContactsMixin, AgeRegionClosureMixin, PrevaccinationMixin, EpidemicDynamicsMixin):
        assert issubclass(models.AgeRegionClosureModel, mixin)
    assert not issubclass(models.AgeRegionClosureModel, ScreeningMixin)
    assert models.AgeRegionClosureModel.contact_rates_for is AgeRegionClosureMixin.contact_rates_for
    assert models.AgeRegionClosureModel.step_forward is EpidemicDynamicsMixin.step_forward
    assert models.AgeRegionClosureModel.final_state_memory is EpidemicDynamicsMixin.final_state_memory
    assert models.AgeRegionClosureModel.preview_prevaccination is PrevaccinationMixin.preview_prevaccination
    assert "set_closure" in models.AgeRegionClosureModel.__dict__
    assert "set_prevaccination" in models.AgeRegionClosureModel.__dict__
    assert not hasattr(models.AgeRegionClosureModel, "set_screening_rates")


def test_age_region_screening_model_composes_its_four_focused_mixins():
    """The screening model contains no closure control surface."""
    for mixin in (AgeRegionContactsMixin, ScreeningMixin, PrevaccinationMixin, EpidemicDynamicsMixin):
        assert issubclass(models.AgeRegionScreeningModel, mixin)
    assert not issubclass(models.AgeRegionScreeningModel, AgeRegionClosureMixin)
    assert models.AgeRegionScreeningModel.step_forward is EpidemicDynamicsMixin.step_forward
    assert models.AgeRegionScreeningModel.final_state_memory is EpidemicDynamicsMixin.final_state_memory
    assert models.AgeRegionScreeningModel.effective_infectiousness_for_screening is ScreeningMixin.effective_infectiousness_for_screening
    assert models.AgeRegionScreeningModel.preview_prevaccination is PrevaccinationMixin.preview_prevaccination
    assert "set_screening_rates" in models.AgeRegionScreeningModel.__dict__
    assert "set_prevaccination" in models.AgeRegionScreeningModel.__dict__
    assert not hasattr(models.AgeRegionScreeningModel, "set_closure")


def test_retired_runtime_branches_are_absent():
    """Standalone open/spatial/growth modules must stay outside the active tree."""
    assert "SpatialMixingInputs" not in data_loaders.__all__
    assert "load_spatial_mixing_inputs" not in data_loaders.__all__
    for module_name in ("src.models.sir_model", "src.models.sir_age_region_closure_model", "src.models.sir_age_region_screening_model", "src.models._mixins.residence_contacts", "src.data_loaders.spatial_mixing", "src.epidemiology.growth"):
        assert find_spec(module_name) is None
