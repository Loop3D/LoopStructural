from LoopStructural.modelling.core import _native_build
from LoopStructural.modelling.features.builders._base_builder import BaseBuilder


def test_make_job_does_not_build_unconformity_parent(native_build_on, case_model, monkeypatch):
    model = case_model("an_erosional_unconformity", True)
    feature = model["lower"]

    def spy(self, *args, **kwargs):
        raise AssertionError("make_job must not build")

    monkeypatch.setattr(BaseBuilder, "update", spy)
    monkeypatch.setattr(BaseBuilder, "up_to_date", spy)
    try:
        _native_build.make_job(feature, None, 0)
    except _native_build._NotNative as error:
        assert "dependency" in str(error)
