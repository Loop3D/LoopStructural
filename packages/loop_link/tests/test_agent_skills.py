"""Checks of the agent skills in ``packages/loop_link/agent-skills``.

The tests check the plugin files and run the examples of the skills against the fake viewer.
When you change an example in a ``SKILL.md`` file, change the test here too.
"""

from __future__ import annotations

import json
import re
import sys
import threading
from pathlib import Path

import numpy as np
import pytest
from loop_link import (
    BlockModel,
    Camera,
    Categorical,
    ColourSettings,
    InvalidInputError,
    Points,
    Viewer,
    push_objects,
)
from loop_link.testing import FakeViewer

PLUGIN = Path(__file__).resolve().parents[1] / "agent-skills"
REPO = Path(__file__).resolve().parents[3]
SKILLS = ("connect", "send-data", "filter-colour", "selection-fetch", "tags-notes", "tool-commands")
WAIT = 3.0


# -- plugin files ---------------------------------------------------------------------------


def _frontmatter(path: Path) -> dict[str, str]:
    """Return the simple ``key: value`` fields of the YAML frontmatter of a file."""
    text = path.read_text(encoding="utf-8")
    match = re.match(r"---\n(.*?)\n---\n", text, re.DOTALL)
    assert match, f"{path} has no frontmatter"
    fields = {}
    for line in match.group(1).splitlines():
        key, _, value = line.partition(":")
        fields[key.strip()] = value.strip()
    return fields


@pytest.mark.parametrize("skill", SKILLS)
def test_skill_frontmatter(skill: str) -> None:
    """Each skill has a name equal to its folder and a description of a usable length."""
    name = f"loop3d-{skill}"
    fields = _frontmatter(PLUGIN / "skills" / name / "SKILL.md")
    assert fields["name"] == name
    assert 100 < len(fields["description"]) < 1024


def test_plugin_and_marketplace_files() -> None:
    """The plugin manifest and the marketplace entry agree."""
    plugin = json.loads((PLUGIN / ".claude-plugin" / "plugin.json").read_text(encoding="utf-8"))
    market = json.loads((REPO / ".claude-plugin" / "marketplace.json").read_text(encoding="utf-8"))
    entry = next(p for p in market["plugins"] if p["name"] == plugin["name"])
    assert (REPO / entry["source"]).resolve() == PLUGIN.resolve()
    assert market["owner"]["name"]


# -- fake viewer ----------------------------------------------------------------------------


@pytest.fixture
def fake(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """Start a fake viewer of protocol 1.20 and publish it as loop3d publishes a viewer.

    The instance file goes in the ``loop3d`` settings folder of a temporary home, and the
    token goes in ``LOOP3D_TOKEN``. A ``Viewer()`` with no arguments must find it.
    """
    home = tmp_path / "home"
    monkeypatch.setenv("APPDATA", str(home))
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("USERPROFILE", str(home))
    monkeypatch.setenv("LOOP3D_TOKEN", "secret")
    monkeypatch.delenv("GEOVIEWER_TOKEN", raising=False)
    viewer = FakeViewer(protocol_minor=20)
    settings = home / "loop3d" if sys.platform == "win32" else home / ".loop3d"
    viewer.write_instance_file(settings)
    try:
        yield viewer
    finally:
        viewer.close()


def _samples() -> Points:
    """Return the points of the send-data example."""
    xyz = np.random.default_rng(0).random((100, 3)) * 1000.0
    return Points(
        xyz,
        properties={
            "grade": xyz[:, 2] / 1000.0,
            "unit": Categorical(codes=np.arange(100) % 3, names=["A", "B", "C"]),
        },
    )


# -- loop3d-connect -------------------------------------------------------------------------


def test_connect_with_defaults(fake: FakeViewer) -> None:
    """loop3d-connect: ``Viewer()`` finds a viewer in the loop3d folder with LOOP3D_TOKEN."""
    with Viewer(timeout=WAIT) as viewer:
        assert viewer.scene_crs == fake.crs
        assert viewer.inventory() == []


# -- loop3d-send-data -----------------------------------------------------------------------


def test_send_points_in_group(fake: FakeViewer) -> None:
    """loop3d-send-data: a group and points with a number and a category property."""
    with Viewer(timeout=WAIT) as viewer:
        viewer.send_group("samples", name="Samples")
        viewer.send(_samples(), id="samples/points", name="Points", parent="samples")
        viewer.flush()
        ids = {entry.id for entry in viewer.inventory()}
    assert {"samples", "samples/points"} <= ids
    assert {"samples", "samples/points"} <= set(fake.objects)


def test_push_objects_replace_prefix(fake: FakeViewer) -> None:
    """loop3d-send-data: push_objects with replace_prefix removes old objects, not groups."""
    grid = BlockModel((0, 0, 0), (1, 1, 1), (4, 4, 4))
    with Viewer(timeout=WAIT) as viewer:
        viewer.send_group("model", name="Model")
        viewer.send(grid, id="model/old", parent="model")
        viewer.flush()
        items = [("model/block", grid, {"name": "Block model", "parent": "model"})]
        result = push_objects(viewer, items, replace_prefix="model/")
        viewer.flush()
    assert result.sent == 1
    assert result.removed == 1
    assert "objects sent to" in result.summary()
    assert "model" in fake.objects
    assert "model/old" not in fake.objects


def test_send_loopstructural_geometry(fake: FakeViewer) -> None:
    """loop3d-send-data: send accepts loop_common Surface and StructuredGrid objects."""
    geometry = pytest.importorskip("loop_common.geometry")
    surface = geometry.Surface(
        vertices=np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]]),
        triangles=np.array([[0, 1, 2]]),
        name="top",
    )
    with Viewer(timeout=WAIT) as viewer:
        items = [(f"model/{surface.name}", surface, {"name": surface.name})]
        result = push_objects(viewer, items)
        viewer.flush()
    assert result.sent == 1
    assert "model/top" in fake.objects


# -- loop3d-filter-colour -------------------------------------------------------------------


def test_colour_and_filters(fake: FakeViewer) -> None:
    """loop3d-filter-colour: ColourSettings, a range filter, a value filter and a remove."""
    with Viewer(timeout=WAIT) as viewer:
        viewer.send(_samples(), id="samples/points")
        viewer.flush()
        viewer.apply_colour(
            "samples/points",
            ColourSettings(array="grade", colour_map="viridis", range=(0.0, 1.0), scale="linear"),
        )
        assert "viridis" in viewer.colour_map_names()
        result = viewer.filter_range("samples/points", "grade", 0.5, 1.0)
        assert result.total == 100
        assert result.passing is not None and 0 < result.passing < 100
        viewer.filter_values("samples/points", "unit", [0, 2], exclude=True)
        viewer.filter_remove("samples/points", "grade")
        viewer.set_object_colour("samples/points", (200, 80, 40))
        with pytest.raises(InvalidInputError, match="viridis"):
            viewer.set_colour_map("samples/points", "no-such-map")
    assert fake.colouring["samples/points"]
    assert set(fake.filters["samples/points"]) == {"unit"}


def test_colour_settings_check_values() -> None:
    """loop3d-filter-colour: a bad ColourSettings value gives InvalidInputError."""
    with pytest.raises(InvalidInputError, match="range"):
        ColourSettings(range=(1.0, 0.0))


def test_filter_cancel_event(fake: FakeViewer) -> None:
    """loop3d-filter-colour: a filter call accepts a cancel event and a progress callback."""
    with Viewer(timeout=WAIT) as viewer:
        viewer.send(_samples(), id="samples/points")
        viewer.flush()
        fractions: list[float] = []
        result = viewer.filter_range(
            "samples/points",
            "grade",
            0.0,
            0.5,
            cancel=threading.Event(),
            progress=fractions.append,
        )
    assert result.total == 100


# -- loop3d-selection-fetch -----------------------------------------------------------------


def test_select_read_watch_and_fetch(fake: FakeViewer) -> None:
    """loop3d-selection-fetch: select, read, watch, fetch and the selected-cells flow."""
    grade = np.linspace(0.0, 1.0, 64)
    grid = BlockModel((0, 0, 0), (1, 1, 1), (4, 4, 4), cell_properties={"grade": grade})
    with Viewer(timeout=WAIT) as viewer:
        assert viewer.selection().empty
        viewer.send(grid, id="model/block")
        viewer.flush()
        counts = viewer.select("model/block", cells=np.flatnonzero(grade > 0.8))
        assert counts["cell"] == int((grade > 0.8).sum())

        seen: list[object] = []
        watcher = viewer.watch_selection(seen.append, interval=0.05, initial=True)
        assert watcher.running
        watcher.stop()
        assert watcher.error is None
        assert seen and seen[0].object_id == "model/block"

        sel = viewer.selection()
        result = viewer.fetch(sel.object_id)
        assert result.object_type and result.revision >= 1
        values = result.object.cell_properties["grade"][sel.cells]
        assert values.min() > 0.8
        viewer.release_data()

        viewer.select("model/block", cells=[])
        assert viewer.selection().empty


# -- loop3d-tags-notes ----------------------------------------------------------------------


def test_tags_and_notes(fake: FakeViewer) -> None:
    """loop3d-tags-notes: add, colour, list, read and remove a tag, and set and clear a note."""
    with Viewer(timeout=WAIT) as viewer:
        for object_id in ("model/fault_1", "model/fault_2"):
            viewer.send(_samples(), id=object_id)
        viewer.flush()

        viewer.add_tag(["model/fault_1", "model/fault_2"], "checked")
        viewer.set_tag_colour("checked", (46, 125, 50))
        [tag] = viewer.tags()
        assert (tag.name, tag.objects, tag.colour) == ("checked", 2, (46, 125, 50))
        assert viewer.object_tags("model/fault_1") == ["checked"]
        viewer.remove_tag("model/fault_2", "checked")

        tagged = [e.id for e in viewer.inventory() if "checked" in viewer.object_tags(e.id)]
        assert tagged == ["model/fault_1"]

        viewer.set_note("model/fault_1", "Dip from the 2024 survey.\nCheck the south end.")
        assert viewer.note("model/fault_1").endswith("south end.")
        viewer.set_note("model/fault_1", "")
        assert viewer.note("model/fault_1") == ""

        with pytest.raises(InvalidInputError):
            viewer.add_tag("model/fault_1", "x" * 33)


# -- loop3d-tool-commands -------------------------------------------------------------------


def test_tool_commands(fake: FakeViewer, tmp_path: Path) -> None:
    """loop3d-tool-commands: list and run commands, take a screenshot, and pick."""
    fake.pick_hits = [
        {"object": "model/fault_1", "position": [500000.0, 7000000.0, 10.0], "distance": 990.0}
    ]
    with Viewer(timeout=WAIT) as viewer:
        commands = {c.name: c for c in viewer.list_commands()}
        assert "factor" in commands["view.set_exaggeration"].input_schema["properties"]

        assert viewer.run_command("view.set_exaggeration", {"factor": 2.5}) == {"status": "done"}
        viewer.run_command("view.zoom_all")
        assert viewer.run_command("slice.list")["slices"] == []
        assert fake.exaggeration == 2.5

        shot = viewer.screenshot(160, 90)
        assert shot.image.shape == (90, 160, 4)
        assert shot.save(tmp_path / "view.png").read_bytes().startswith(b"\x89PNG")
        camera = Camera(position=(500100, 7000200, 300), target=(500000, 7000000, 0))
        assert viewer.screenshot(80, 60, camera=camera).width == 80

        result = viewer.pick_ray((500000, 7000000, 1000), (0, 0, -1), tolerance=1.0, max_hits=5)
        [hit] = result.hits
        assert (hit.object_id, hit.position[2]) == ("model/fault_1", 10.0)
        assert not viewer.pick_point(640, 360).truncated

        with pytest.raises(InvalidInputError, match="list_commands"):
            viewer.run_command("view.no_such_command")
