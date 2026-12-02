"""Tests for the regenerate command (FR-009, FR-012)."""

from __future__ import annotations

import json
import platform
from pathlib import Path

import pytest

from tests.model_golden import cases, regenerate


@pytest.fixture
def case_dir(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> Path:
    """Point the case directory to a temporary path."""
    # The command must never write in the real cases directory.
    monkeypatch.setattr(cases, "CASES_DIR", tmp_path)
    monkeypatch.setattr(regenerate, "CASES_DIR", tmp_path, raising=False)
    return tmp_path


def test_write_without_reason_is_an_error() -> None:
    """The ``--write`` option needs ``--reason``."""
    with pytest.raises(SystemExit) as info:
        regenerate.main(["--write"])
    assert info.value.code == 2


def test_write_case_files_and_reference_json(case_dir: Path) -> None:
    """``write_case`` writes four files and a valid ``reference.json``."""
    case = cases.get_case("an_flat_layers")
    regenerate.write_case(case, "test")
    directory = case_dir / "an_flat_layers"
    for name in ("recipe.yaml", "data.csv", "reference.npz", "reference.json"):
        assert (directory / name).is_file()
    assert regenerate.validate_case(case) == []
    text = (directory / "reference.json").read_text()
    ref = json.loads(text)
    assert ref["reason"] == "test"
    for key in (
        "schema",
        "version",
        "case",
        "source",
        "engine",
        "recipe_sha256",
        "data_sha256",
        "reference_sha256",
        "box_size",
        "tags",
        "provenance",
    ):
        assert key in ref
    prov = ref["provenance"]
    assert "commit" in prov
    assert "os" in prov
    assert "threads" in prov
    assert "cpu" in prov["computer"]
    assert platform.node() not in text


def test_changed_data_is_a_problem(case_dir: Path) -> None:
    """A changed byte in ``data.csv`` makes ``validate_case`` report a problem."""
    case = cases.get_case("an_flat_layers")
    regenerate.write_case(case, "test")
    path = case_dir / "an_flat_layers" / "data.csv"
    data = bytearray(path.read_bytes())
    data[-2] = ord("7") if data[-2] != ord("7") else ord("8")
    path.write_bytes(bytes(data))
    assert regenerate.validate_case(case) != []
