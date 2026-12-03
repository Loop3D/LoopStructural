"""Tests of the engine comparison and the report."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from LoopStructural import GeologicalModel
from LoopStructural.modelling.core._recipe_schema import RecipeError
from tests.model_golden import cases, compare, engines
from tests.model_golden.cases import BuildCase

CASE_ID = "tc_flat"
RECORD_KEYS = {
    "case",
    "tier",
    "measure",
    "feature",
    "value_a",
    "value_b",
    "difference",
    "tolerance",
    "status",
    "reason",
    "required",
}
REPORT_KEYS = {
    "schema",
    "version",
    "engine_a",
    "engine_b",
    "tier",
    "stage",
    "commit",
    "created",
    "passed",
    "counts",
    "records",
}


def _flat_model() -> GeologicalModel:
    """Make a small model with flat layers (val = z)."""
    rng = np.random.default_rng(0)
    rows = []
    for z in (10.0, 20.0, 30.0, 40.0):
        for x, y in rng.uniform(10, 90, size=(4, 2)):
            rows.append(dict(X=x, Y=y, Z=z, feature_name="strati", val=z))
    rows.append(dict(X=50.0, Y=50.0, Z=25.0, feature_name="strati", nx=0.0, ny=0.0, nz=1.0))
    model = GeologicalModel([0, 0, 0], [100, 100, 50])
    model.data = pd.DataFrame(rows)
    model.create_and_add_foliation("strati", interpolatortype="FDI", nelements=2000)
    return model


@pytest.fixture
def flat_case(tmp_path, monkeypatch):
    """Register one small case in a temporary case folder."""
    cases_dir = tmp_path / "cases"
    folder = cases_dir / CASE_ID
    folder.mkdir(parents=True)
    model = _flat_model()
    model.save_recipe(folder / "recipe.yaml", data_reference="data.csv")
    model.data.to_csv(folder / "data.csv", index=False)
    case = BuildCase(CASE_ID, "test", "flat", False)
    monkeypatch.setattr(cases, "CASES_DIR", cases_dir)
    monkeypatch.setattr(cases, "all_cases", lambda: {CASE_ID: case})
    # The comparison module can hold its own name for the function.
    monkeypatch.setattr(compare, "all_cases", lambda: {CASE_ID: case}, raising=False)
    monkeypatch.setattr(engines, "ENGINES", dict(engines.ENGINES))
    return case


def _stage_dir(tmp_path, monkeypatch) -> Path:
    """Write a stage file that requires the test case."""
    stages = tmp_path / "stages"
    stages.mkdir()
    (stages / "tstage.yaml").write_text(f"stage: tstage\nexclude_tags: []\ncases: [{CASE_ID}]\n")
    monkeypatch.setattr(cases, "STAGES_DIR", stages)
    return stages


def _unsupported_engine(name: str) -> engines.Engine:
    def build(recipe_path, solved_fields):
        raise engines.NotSupported("no")

    return engines.Engine(name, build)


def _shifted_engine(name: str, tmp_path: Path) -> engines.Engine:
    """Make an engine that adds 5 to the value data before the build."""

    def build(recipe_path, solved_fields):
        copy = tmp_path / f"shifted_{name}"
        copy.mkdir(exist_ok=True)
        data = pd.read_csv(Path(recipe_path).parent / "data.csv")
        data["val"] = data["val"] + 5.0
        data.to_csv(copy / "data.csv", index=False)
        (copy / "recipe.yaml").write_text(Path(recipe_path).read_text())
        return engines.get_engine("python").build(copy / "recipe.yaml", solved_fields)

    return engines.Engine(name, build)


def test_same_engine_passes_and_report_has_schema(flat_case, tmp_path):
    report = compare.compare_engines("python", "python", tier="re-solve", workdir=tmp_path / "w")
    assert report.passed, report.summary()
    document = report.to_dict()
    assert set(document) == REPORT_KEYS
    assert document["schema"] == "LoopStructural.ModelGoldenReport"
    assert document["version"] == 1
    assert document["passed"] is True
    assert document["records"]
    for record in document["records"]:
        assert set(record) == RECORD_KEYS
        assert record["case"] == CASE_ID
    assert sum(document["counts"].values()) == len(document["records"])
    path = tmp_path / "report.json"
    report.write(path)
    assert json.loads(path.read_text())["schema"] == "LoopStructural.ModelGoldenReport"


def test_not_supported_engine_gives_one_record_and_passes(flat_case, tmp_path):
    engines.register_engine(_unsupported_engine("ns"))
    report = compare.compare_engines("python", "ns", tier="re-solve", workdir=tmp_path / "w")
    assert len(report.records) == 1
    record = report.records[0]
    assert record.measure == "build"
    assert record.status == "not_supported"
    assert record.reason == "ns: no"
    assert record.required is False
    assert report.passed


def test_required_not_supported_case_fails(flat_case, tmp_path, monkeypatch):
    _stage_dir(tmp_path, monkeypatch)
    engines.register_engine(_unsupported_engine("ns"))
    report = compare.compare_engines(
        "python", "ns", tier="re-solve", stage="tstage", workdir=tmp_path / "w"
    )
    assert report.records[0].status == "not_supported"
    assert report.records[0].required is True
    assert not report.passed


def test_shifted_values_fail_and_summary_names_the_failure(flat_case, tmp_path):
    engines.register_engine(_shifted_engine("shift", tmp_path))
    report = compare.compare_engines("python", "shift", tier="re-solve", workdir=tmp_path / "w")
    assert not report.passed
    failed = [r for r in report.failures() if r.measure == "surface_distance"]
    assert failed
    assert all(3.0 < r.difference < 7.0 for r in failed)
    summary = report.summary()
    assert CASE_ID in summary
    assert "surface_distance" in summary
    assert failed[0].feature in summary


def test_same_field_tier_rejects_the_reference_engine(flat_case, tmp_path):
    with pytest.raises(ValueError):
        compare.compare_engines("reference", "python", tier="same-field", workdir=tmp_path / "w")


def test_main_returns_exit_code_and_writes_report(flat_case, tmp_path):
    path = tmp_path / "out" / "report.json"
    path.parent.mkdir()
    code = compare.main(
        [
            "--engine-a",
            "python",
            "--engine-b",
            "python",
            "--tier",
            "re-solve",
            "--case",
            CASE_ID,
            "--report",
            str(path),
        ]
    )
    assert code == 0
    assert json.loads(path.read_text())["passed"] is True


def test_same_field_python_vs_python_passes(flat_case, tmp_path):
    report = compare.compare_engines("python", "python", tier="same-field", workdir=tmp_path / "w")
    assert report.passed, report.summary()


def test_same_field_recipe_error_is_not_supported(flat_case, tmp_path, monkeypatch):
    def boom(*a, **k):
        raise RecipeError("feature strati has a P2 support")

    monkeypatch.setattr(compare, "save_solved_fields", boom)
    report = compare.compare_engines("python", "python", tier="same-field", workdir=tmp_path / "w")
    assert [r.status for r in report.records] == ["not_supported"]
    assert report.passed


def test_unknown_case_id_raises(flat_case, tmp_path):
    with pytest.raises(ValueError, match="Unknown case"):
        compare.compare_engines("python", "python", tier="same-field", cases=["nope"], workdir=tmp_path / "w")
