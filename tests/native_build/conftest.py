import pytest

from LoopStructural import LoopStructuralConfig
from LoopStructural.modelling.core.geological_model import GeologicalModel
from tests.model_golden.cases import get_case


@pytest.fixture
def native_build_on():
    lmc = pytest.importorskip("loop_model_core")
    if getattr(lmc, "NATIVE_MODEL_VERSION", 0) < 2:
        pytest.skip("loop_model_core NATIVE_MODEL_VERSION < 2")
    old = LoopStructuralConfig.native_model
    LoopStructuralConfig.native_model = True
    yield
    LoopStructuralConfig.native_model = old


@pytest.fixture
def case_model():
    def make(case_id: str, native: bool) -> GeologicalModel:
        model = GeologicalModel.load_recipe(get_case(case_id).recipe_path, solved_fields=False)
        model._native_model_enabled = native
        model._native_build_enabled = native
        return model

    return make


@pytest.fixture(autouse=True)
def _clear_logged():
    from LoopStructural.modelling.core import _native_build

    _native_build._LOGGED.clear()
    yield
    _native_build._LOGGED.clear()
