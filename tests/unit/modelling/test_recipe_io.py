"""Tests for the recipe readers and writers (SC-007, FR-014).

The tests check YAML 1.2 float handling, the JSON deprecation path,
the missing-file error, the solved-field path and the recipe digest.
"""

import math
import pathlib
import struct
import warnings

import numpy as np
import pytest

from LoopStructural.modelling.core._recipe_io import (
    dump_recipe_yaml,
    parse_recipe_text,
    read_recipe_file,
    recipe_digest,
    solved_fields_path,
    write_recipe_file,
)


def _bits(x: float) -> bytes:
    # Compare the exact 64-bit pattern, so -0.0 and 0.0 differ.
    return struct.pack("<d", x)


def _round_trip_yaml(values: list) -> list:
    # Dump a list as YAML text and read it back.
    text = dump_recipe_yaml({"v": values})
    return parse_recipe_text(text, json_format=False)["v"]


def _random_floats() -> list:
    # 1000 values with both signs and a wide range of magnitudes.
    rng = np.random.default_rng(12)
    uniform = rng.uniform(-1.0, 1.0, 500)
    magnitudes = 10.0 ** rng.uniform(-300.0, 300.0, 500)
    signs = rng.choice([-1.0, 1.0], 500)
    log_uniform = signs * magnitudes
    values = np.concatenate([uniform, log_uniform])
    return [float(x) for x in values]


SPECIAL_VALUES = [1e-08, 0.0, -0.0, 5e-324, math.inf, -math.inf]


def test_random_floats_round_trip_bit_for_bit():
    values = _random_floats()
    assert len(values) == 1000

    back = _round_trip_yaml(values)

    assert len(back) == len(values)
    for original, restored in zip(values, back):
        assert _bits(restored) == _bits(original)


def test_special_floats_round_trip_bit_for_bit():
    back = _round_trip_yaml(SPECIAL_VALUES)

    assert len(back) == len(SPECIAL_VALUES)
    for original, restored in zip(SPECIAL_VALUES, back):
        assert _bits(restored) == _bits(original)


def test_nan_reads_as_nan():
    back = _round_trip_yaml([math.nan])

    assert math.isnan(back[0])


def test_plain_scientific_text_reads_as_float():
    parsed = parse_recipe_text("v: 1e-08\n", json_format=False)

    assert isinstance(parsed["v"], float)
    assert _bits(parsed["v"]) == _bits(1e-08)


def test_yaml_no_reads_as_string():
    # YAML 1.2 does not treat "no" as a boolean.
    parsed = parse_recipe_text("v: no\n", json_format=False)

    assert parsed["v"] == "no"
    assert isinstance(parsed["v"], str)


def test_json_path_warns_on_write_and_reads_back(tmp_path: pathlib.Path):
    recipe = {"v": [1.5, -0.0, 1e-08]}
    path = tmp_path / "m.json"

    # Record warnings, so that any error from the call is not hidden.
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        write_recipe_file(recipe, path)

    assert any(issubclass(w.category, DeprecationWarning) for w in caught)
    assert path.exists()
    back = read_recipe_file(path)
    assert back["v"][0] == 1.5
    assert _bits(back["v"][1]) == _bits(-0.0)
    assert _bits(back["v"][2]) == _bits(1e-08)


def test_yaml_path_round_trips_through_file(tmp_path: pathlib.Path):
    recipe = {"v": SPECIAL_VALUES}
    path = tmp_path / "m.yaml"

    write_recipe_file(recipe, path)
    back = read_recipe_file(path)

    for original, restored in zip(SPECIAL_VALUES, back["v"]):
        assert _bits(restored) == _bits(original)


def test_missing_file_raises_with_path(tmp_path: pathlib.Path):
    path = tmp_path / "does_not_exist.yaml"

    with pytest.raises(FileNotFoundError) as excinfo:
        read_recipe_file(path)

    assert str(path) in str(excinfo.value)


def test_solved_fields_path_is_next_to_recipe():
    assert solved_fields_path("a/m.yaml") == pathlib.Path("a/m.fields.npz")


def test_digest_does_not_depend_on_key_order():
    first = {"name": "m", "faults": [1, 2], "origin": [0.0, 1.0, 2.0]}
    second = {"origin": [0.0, 1.0, 2.0], "faults": [1, 2], "name": "m"}

    assert recipe_digest(first) == recipe_digest(second)
