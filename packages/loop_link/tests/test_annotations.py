"""Tests of the tag and note methods of the viewer (loop3d spec 124)."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from loop_link import Tag
from loop_link.annotations import parse_colour_text, parse_tag_list, run_reply
from loop_link.errors import InvalidInputError, MissingFeatureError
from loop_link.objects import Points
from loop_link.protocol import ProtocolError
from loop_link.testing import FakeViewer

WAIT = 3.0


def _points() -> Points:
    return Points(np.zeros((2, 3)))


@pytest.fixture
def viewer(viewer_factory: Callable[..., Any]) -> Any:
    """Return a viewer that has sent the objects ``a``, ``b`` and ``c``."""
    made = viewer_factory(timeout=WAIT)
    for object_id in ("a", "b", "c"):
        made.send(_points(), id=object_id)
    made.flush()
    return made


def _commands(fake: FakeViewer) -> list[dict[str, Any]]:
    return [
        frame.header for frame in fake.tool_requests if frame.header.get("type") == "command.run"
    ]


# Tags


def test_new_scene_has_no_tags(viewer):
    assert viewer.tags() == []
    assert viewer.object_tags("a") == []


def test_add_tag_to_many_objects_makes_one_tag(viewer, fake_viewer):
    viewer.add_tag(["a", "b"], "checked")
    viewer.add_tag("c", "Checked")
    [tag] = viewer.tags()
    assert tag.name == "checked"
    assert tag.objects == 3
    assert len(tag.colour) == 3
    assert viewer.object_tags("b") == ["checked"]
    sent = _commands(fake_viewer.viewer)
    assert sent[0]["command"] == "tag.add"
    assert sent[0]["input"] == {"ids": ["a", "b"], "name": "checked"}


def test_add_tag_accepts_a_tuple_and_strips_spaces(viewer, fake_viewer):
    viewer.add_tag(("a", "b"), "  final  ")
    assert viewer.object_tags("a") == ["final"]
    assert _commands(fake_viewer.viewer)[0]["input"]["name"] == "final"


def test_remove_tag_keeps_the_tag_in_the_list(viewer):
    viewer.add_tag(["a", "b"], "checked")
    viewer.remove_tag(["a", "b"], "checked")
    assert viewer.object_tags("a") == []
    assert viewer.tags() == [Tag("checked", viewer.tags()[0].colour, 0)]


def test_rename_tag(viewer):
    viewer.add_tag("a", "to chek")
    viewer.rename_tag("to chek", "to check")
    assert viewer.object_tags("a") == ["to check"]


def test_rename_to_a_name_in_use_is_refused(viewer):
    viewer.add_tag("a", "one")
    viewer.add_tag("b", "two")
    with pytest.raises(InvalidInputError, match="exists"):
        viewer.rename_tag("one", "TWO")


def test_set_tag_colour(viewer, fake_viewer):
    viewer.add_tag("a", "final")
    viewer.set_tag_colour("final", (46, 125, 50))
    assert viewer.tags()[0].colour == (46, 125, 50)
    assert _commands(fake_viewer.viewer)[-2]["input"] == {"name": "final", "colour": "#2e7d32"}


def test_delete_tag_removes_it_from_all_objects(viewer):
    viewer.add_tag(["a", "b"], "old")
    viewer.delete_tag("old")
    assert viewer.tags() == []
    assert viewer.object_tags("a") == []


def test_unknown_tag_is_refused(viewer):
    with pytest.raises(InvalidInputError, match="no tag"):
        viewer.delete_tag("nothing")


def test_unknown_object_is_refused(viewer):
    with pytest.raises(InvalidInputError, match="no object"):
        viewer.add_tag(["a", "missing"], "checked")
    with pytest.raises(InvalidInputError, match="no object"):
        viewer.object_tags("missing")


@pytest.mark.parametrize(
    ("call", "args"),
    [
        ("add_tag", ([], "x")),
        ("add_tag", ("a", "")),
        ("add_tag", ("a", "   ")),
        ("add_tag", ("a", "x" * 33)),
        ("add_tag", (b"a", "x")),
        ("add_tag", (["a", 1], "x")),
        ("rename_tag", ("x", "")),
        ("set_tag_colour", ("x", (0, 0, 256))),
        ("set_tag_colour", ("x", "#000000")),
        ("object_tags", ("",)),
    ],
)
def test_bad_arguments_send_nothing(viewer, fake_viewer, call, args):
    with pytest.raises(InvalidInputError):
        getattr(viewer, call)(*args)
    assert _commands(fake_viewer.viewer) == []


def test_removed_object_loses_its_tags(viewer):
    viewer.add_tag(["a", "b"], "checked")
    viewer.remove("a")
    viewer.flush()
    assert viewer.tags()[0].objects == 1


# Notes


def test_note_set_get_and_remove(viewer):
    assert viewer.note("a") == ""
    viewer.set_note("a", "Check the dip.\nSecond line.")
    assert viewer.note("a") == "Check the dip.\nSecond line."
    viewer.set_note("a", "")
    assert viewer.note("a") == ""


def test_note_of_unknown_object_is_refused(viewer):
    with pytest.raises(InvalidInputError, match="no object"):
        viewer.note("missing")
    with pytest.raises(InvalidInputError, match="no object"):
        viewer.set_note("missing", "x")


def test_note_too_long_sends_nothing(viewer, fake_viewer):
    with pytest.raises(InvalidInputError, match="100000"):
        viewer.set_note("a", "x" * 100_001)
    with pytest.raises(InvalidInputError):
        viewer.set_note("a", None)
    assert _commands(fake_viewer.viewer) == []


# An older viewer


def test_older_viewer_gives_missing_feature(tmp_path: Path, viewer_factory):
    fake = FakeViewer(annotations=False)
    try:
        fake.write_instance_file(tmp_path / "old")
        viewer = viewer_factory(settings_dir=tmp_path / "old", timeout=WAIT)
        with pytest.raises(MissingFeatureError, match="spec 124"):
            viewer.tags()
        with pytest.raises(MissingFeatureError):
            viewer.set_note("a", "x")
    finally:
        fake.close()


# Reply parsing


def test_parse_tag_list():
    result = {"tags": [{"name": "final", "colour": "#2E7D32", "objects": 2}]}
    assert parse_tag_list(result) == [Tag("final", (46, 125, 50), 2)]


@pytest.mark.parametrize(
    "result",
    [
        {},
        {"tags": "final"},
        {"tags": [{"name": 1, "colour": "#000000", "objects": 0}]},
        {"tags": [{"name": "x", "colour": "red", "objects": 0}]},
        {"tags": [{"name": "x", "colour": "#000000", "objects": -1}]},
        {"tags": [{"name": "x", "colour": "#000000", "objects": True}]},
    ],
)
def test_parse_tag_list_refuses_bad_replies(result):
    with pytest.raises(ProtocolError):
        parse_tag_list(result)


def test_parse_colour_text():
    assert parse_colour_text("#ff0001") == (255, 0, 1)


class _Tool:
    """A tool connection that gives one ``command.result`` body."""

    def __init__(self, result: object) -> None:
        self.result = result

    def request(self, build, **_: Any):
        from loop_link.protocol import Frame

        return Frame(header={"type": "command.result", "result": self.result}, buffers={})


def test_run_reply_gives_a_reply_without_status():
    assert run_reply(_Tool({"tags": []}), "tag.list", {}) == {"tags": []}


def test_run_reply_raises_for_a_refused_status():
    with pytest.raises(InvalidInputError, match="no"):
        run_reply(_Tool({"status": "refused", "text": "no"}), "tag.add", {})


def test_run_reply_raises_for_a_result_that_is_not_a_mapping():
    with pytest.raises(ProtocolError):
        run_reply(_Tool(["x"]), "tag.list", {})
