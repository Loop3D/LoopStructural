"""Tests for the case list, tags and stage files (spec 008 FR-001, FR-011)."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from LoopStructural.modelling.core._recipe_io import write_recipe_file
from tests.model_golden import cases

# Examples that FR-001 names. Each one must be the source of a case.
FR001_SOURCES = {
    "examples/1_basic/plot_2_surface_modelling.py",
    "examples/1_basic/plot_4_multiple_groups.py",
    "examples/1_basic/plot_5_using_stratigraphic_column.py",
    "examples/1_basic/plot_6_unconformities_and_faults.py",
    "examples/1_basic/plot_7_fault_parameters.py",
    "examples/2_fold/plot_1_adding_folds_to_surfaces.py",
    "examples/2_fold/plot_2_refolded_folds.py",
    "examples/2_fold/plot_3_p2_fold.py",
    "examples/3_fault/plot_1_faulted_intrusion.py",
    "examples/3_fault/plot_2_fault_network.py",
    "examples/3_fault/plot_3_define_fault_displacement.py",
    "examples/3_fault/plot_4_updating_fault_geometry.py",
    "examples/4_advanced/plot_1_model_from_geological_map.py",
    "examples/4_advanced/plot_3_local_weights.py",
}
ANALYTIC_IDS = {
    "an_flat_layers",
    "an_dipping_plane",
    "an_fault_throw",
    "an_fault_tip",
    "an_erosional_unconformity",
    "an_fold",
    "an_fault_splay",
}


def test_example_sources_are_the_fr001_list() -> None:
    sources = {case.source for case in cases.EXAMPLE_CASES.values()}
    assert sources == FR001_SOURCES


def test_example_case_fields() -> None:
    for case_id, case in cases.EXAMPLE_CASES.items():
        assert case_id == "ex_" + case.function
        assert case.case_id == case_id
        assert case.slow is True


def test_analytic_ids_are_present() -> None:
    assert ANALYTIC_IDS <= set(cases.ANALYTIC_CASES)
    for case in cases.ANALYTIC_CASES.values():
        assert case.source == "analytic"
        assert case.slow is False


def _write_case(
    root: Path,
    features: list[dict],
    unconformities: list[dict] | None = None,
    data: dict[str, list] | None = None,
) -> cases.BuildCase:
    """Write a recipe and a data file for one case in ``root``."""
    case = cases.BuildCase("tag_case", "analytic", "tag_case", False)
    directory = root / case.case_id
    directory.mkdir(parents=True)
    model: dict = {"features": features}
    if unconformities:
        model["unconformities"] = unconformities
    write_recipe_file({"model": model}, directory / "recipe.yaml")
    frame = pd.DataFrame(data or {"X": [0.0], "Y": [0.0], "Z": [0.0], "val": [0.0]})
    frame.to_csv(directory / "data.csv", index=False)
    return case


@pytest.mark.parametrize(
    "features, unconformities, data, expected",
    [
        (
            [{"kind": "fault", "name": "f", "splays": ["g"], "settings": {}}],
            None,
            None,
            {"fault", "splay"},
        ),
        (
            [{"kind": "fault", "name": "f", "splays": [], "settings": {}}],
            None,
            None,
            {"fault"},
        ),
        (
            [{"kind": "foliation", "name": "s", "settings": {"interpolatortype": "P2Fold"}}],
            None,
            None,
            {"p2"},
        ),
        (
            [{"kind": "foliation", "name": "s", "settings": {"interpolatortype": "PLI"}}],
            None,
            None,
            {"p1"},
        ),
        (
            [{"kind": "foliation", "name": "s", "regions": [{"kind": "positive"}]}],
            None,
            None,
            {"region"},
        ),
        ([{"kind": "fold_frame", "name": "ff", "settings": {}}], None, None, {"fold"}),
        (
            [{"kind": "foliation", "name": "s", "settings": {}}],
            [{"name": "u"}],
            None,
            {"unconformity"},
        ),
        (
            [{"kind": "foliation", "name": "s", "settings": {}}],
            None,
            {"X": [0.0], "Y": [0.0], "Z": [0.0], "l": [0.0], "u": [1.0]},
            {"inequality"},
        ),
        (
            [{"kind": "foliation", "name": "s", "settings": {}}],
            None,
            None,
            set(),
        ),
    ],
)
def test_case_tags(monkeypatch, tmp_path, features, unconformities, data, expected) -> None:
    monkeypatch.setattr(cases, "CASES_DIR", tmp_path)
    case = _write_case(tmp_path, features, unconformities, data)
    assert cases.case_tags(case) == frozenset(expected)


def _write_stage(directory: Path, name: str, body: str) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    (directory / f"{name}.yaml").write_text(body, encoding="utf-8")


def test_stage_with_unknown_tag_raises(monkeypatch, tmp_path) -> None:
    monkeypatch.setattr(cases, "STAGES_DIR", tmp_path)
    _write_stage(tmp_path, "bad_tag", 'stage: "x"\nexclude_tags: [nonsense]\ncases: []\n')
    with pytest.raises(ValueError):
        cases.load_stage("bad_tag")


def test_stage_with_unknown_case_raises(monkeypatch, tmp_path) -> None:
    monkeypatch.setattr(cases, "STAGES_DIR", tmp_path)
    _write_stage(tmp_path, "bad_case", 'stage: "x"\nexclude_tags: []\ncases: [no_such_case]\n')
    with pytest.raises(ValueError):
        cases.load_stage("bad_case")


def test_real_stage_files_list_the_cases_without_excluded_tags() -> None:
    stages_dir = cases.STAGES_DIR
    for path in sorted(stages_dir.glob("*.yaml")) if stages_dir.is_dir() else []:
        stage = cases.load_stage(path.stem)
        if stage.exclude_tags:
            assert list(stage.cases) == cases.cases_without_tags(stage.exclude_tags)
