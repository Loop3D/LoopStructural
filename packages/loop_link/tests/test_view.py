"""Tests of the tool commands, screenshots and picks of the viewer (loop3d spec 035)."""

from __future__ import annotations

import struct
import threading
import zlib
from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

from loop_link import Camera, CommandInfo, PickHit, PickResult, Screenshot
from loop_link.errors import InvalidInputError, MissingFeatureError
from loop_link.objects import Points
from loop_link.protocol import Frame, ProtocolError
from loop_link.view import encode_png, parse_pick_result, parse_screenshot

WAIT = 3.0

_HIT = {
    "object": "drill-1",
    "position": [500000.125, 7000000.5, 12.5],
    "distance": 31.5,
    "association": "vertex",
    "index": 4,
    "values": [
        {"name": "grade", "value": 1.25},
        {"name": "rock", "value": "basalt"},
        {"name": "ok", "value": True},
    ],
}


@pytest.fixture
def viewer(viewer_factory: Callable[..., Any]) -> Any:
    return viewer_factory(timeout=WAIT)


def _requests(fake: Any, kind: str) -> list[dict[str, Any]]:
    return [frame.header for frame in fake.tool_requests if frame.header.get("type") == kind]


def _read_png(data: bytes) -> np.ndarray:
    """Decode a PNG that ``encode_png`` wrote: one IDAT chunk, filter type 0 rows."""
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    position = 8
    chunks: dict[bytes, bytes] = {}
    while position < len(data):
        (length,) = struct.unpack(">I", data[position : position + 4])
        kind = data[position + 4 : position + 8]
        body = data[position + 8 : position + 8 + length]
        (crc,) = struct.unpack(">I", data[position + 8 + length : position + 12 + length])
        assert crc == zlib.crc32(kind + body) & 0xFFFFFFFF
        chunks[kind] = body
        position += 12 + length
    width, height, depth, colour, *_ = struct.unpack(">IIBBBBB", chunks[b"IHDR"])
    assert (depth, colour) == (8, 6)
    rows = np.frombuffer(zlib.decompress(chunks[b"IDAT"]), dtype=np.uint8)
    rows = rows.reshape(height, width * 4 + 1)
    assert not rows[:, 0].any()
    return rows[:, 1:].reshape(height, width, 4)


# Commands


def test_list_commands_gives_names_and_schemas(viewer):
    commands = viewer.list_commands()
    by_name = {command.name: command for command in commands}
    assert all(isinstance(command, CommandInfo) for command in commands)
    exaggeration = by_name["view.set_exaggeration"]
    assert exaggeration.needs_window
    assert exaggeration.input_schema["required"] == ["factor"]
    assert "colour.set_map" in by_name


def test_run_command_changes_the_viewer(viewer, fake_viewer):
    assert viewer.run_command("view.set_exaggeration", {"factor": 2.5}) == {"status": "done"}
    assert fake_viewer.viewer.exaggeration == 2.5
    [sent] = _requests(fake_viewer.viewer, "command.run")
    assert sent["command"] == "view.set_exaggeration"
    assert sent["input"] == {"factor": 2.5}


def test_run_command_without_input_sends_an_empty_object(viewer, fake_viewer):
    viewer.run_command("view.zoom_all")
    assert fake_viewer.viewer.zoom_all_count == 1
    [sent] = _requests(fake_viewer.viewer, "command.run")
    assert sent["input"] == {}


def test_run_command_returns_the_data_of_a_read_command(viewer):
    assert viewer.run_command("slice.list") == {"slices": []}


def test_unknown_command_names_list_commands(viewer):
    with pytest.raises(InvalidInputError, match="list_commands"):
        viewer.run_command("view.fly_to_moon")


def test_bad_input_is_refused(viewer):
    with pytest.raises(InvalidInputError):
        viewer.run_command("view.set_exaggeration", {"factor": -1})


@pytest.mark.parametrize("name", ["", None, 3])
def test_bad_name_is_refused_before_the_send(viewer, fake_viewer, name):
    with pytest.raises(InvalidInputError):
        viewer.run_command(name)
    assert _requests(fake_viewer.viewer, "command.run") == []


def test_input_must_be_a_mapping(viewer):
    with pytest.raises(InvalidInputError, match="mapping"):
        viewer.run_command("view.zoom_all", ["not", "a", "mapping"])


def test_nan_input_is_refused(viewer):
    with pytest.raises(ProtocolError, match="NaN"):
        viewer.run_command("view.set_exaggeration", {"factor": float("nan")})


def test_window_command_on_headless_viewer(viewer, fake_viewer):
    fake_viewer.viewer.kind = "headless"
    with pytest.raises(MissingFeatureError):
        viewer.run_command("view.zoom_all")
    # A command that needs no window still runs.
    assert viewer.run_command("slice.list") == {"slices": []}


def test_refused_status_raises_invalid_input(viewer, fake_viewer):
    viewer.send(Points(np.zeros((2, 3))), id="p")
    viewer.flush()
    with pytest.raises(InvalidInputError, match="refused"):
        # The object has no array with this name, so the result status is "refused".
        viewer.run_command("colour.set_active", {"id": "p", "array": "grade"})


def test_cancel_event_is_accepted(viewer):
    cancel = threading.Event()
    assert viewer.run_command("view.zoom_all", cancel=cancel) == {"status": "done"}


# Screenshots


def test_screenshot_with_size(viewer, fake_viewer, tmp_path):
    shot = viewer.screenshot(40, 30)
    assert isinstance(shot, Screenshot)
    assert (shot.width, shot.height) == (40, 30)
    assert shot.image.shape == (30, 40, 4)
    assert shot.image.dtype == np.uint8
    assert not shot.see_through_incomplete
    # Red grows to the right and green grows down: the first row is the top row.
    assert shot.image[0, 0, 0] == 0 and shot.image[0, -1, 0] == 255
    assert shot.image[0, 0, 1] == 0 and shot.image[-1, 0, 1] == 255
    path = shot.save(tmp_path / "view.png")
    assert np.array_equal(_read_png(path.read_bytes()), shot.image)
    [sent] = _requests(fake_viewer.viewer, "screenshot.request")
    assert (sent["width"], sent["height"]) == (40, 30)
    assert "camera" not in sent


def test_screenshot_without_size_uses_the_view(viewer, fake_viewer):
    shot = viewer.screenshot()
    assert (shot.width, shot.height) == (64, 48)
    [sent] = _requests(fake_viewer.viewer, "screenshot.request")
    assert "width" not in sent and "height" not in sent


def test_screenshot_sends_the_camera(viewer, fake_viewer):
    camera = Camera(
        position=(500100.0, 7000200.0, 300.0),
        target=(500000.0, 7000000.0, 0.0),
        projection="orthographic",
        height=250.0,
    )
    viewer.screenshot(16, 16, camera=camera)
    [sent] = _requests(fake_viewer.viewer, "screenshot.request")
    assert sent["camera"] == {
        "position": [500100.0, 7000200.0, 300.0],
        "target": [500000.0, 7000000.0, 0.0],
        "projection": "orthographic",
        "height": 250.0,
    }


@pytest.mark.parametrize(
    ("width", "height"),
    [(10, None), (None, 10), (0, 10), (10, 8193), (1.5, 10), (True, 10)],
)
def test_bad_screenshot_size_is_refused_before_the_send(viewer, fake_viewer, width, height):
    with pytest.raises(InvalidInputError):
        viewer.screenshot(width, height)
    assert _requests(fake_viewer.viewer, "screenshot.request") == []


@pytest.mark.parametrize(
    "camera",
    [
        Camera(position=(0, 0), target=(0, 0, 0)),
        Camera(position=(0, 0, 1), target=(0, 0, float("inf"))),
        Camera(position=(0, 0, 1), target=(0, 0, 0), projection="fisheye"),
        Camera(position=(0, 0, 1), target=(0, 0, 0), height=0),
    ],
)
def test_bad_camera_is_refused(viewer, camera):
    with pytest.raises(InvalidInputError):
        viewer.screenshot(8, 8, camera=camera)


def test_parse_screenshot_checks_the_image():
    header = {"type": "screenshot.result", "request": 1, "width": 2, "height": 2}
    with pytest.raises(ProtocolError):
        parse_screenshot(Frame(header=header, buffers={}))
    wrong = np.zeros((2, 3, 4), dtype=np.uint8)
    with pytest.raises(ProtocolError):
        parse_screenshot(Frame(header=header, buffers={"image": wrong}))
    good = np.zeros((2, 2, 4), dtype=np.uint8)
    shot = parse_screenshot(
        Frame(header={**header, "see_through_incomplete": True}, buffers={"image": good})
    )
    assert shot.see_through_incomplete


def test_encode_png_round_trip():
    image = np.arange(3 * 5 * 4, dtype=np.uint8).reshape(3, 5, 4)
    assert np.array_equal(_read_png(encode_png(image)), image)


# Picks


def test_pick_ray_gives_the_hits(viewer, fake_viewer):
    fake_viewer.viewer.pick_hits = [_HIT]
    result = viewer.pick_ray((500000.0, 7000000.0, 100.0), (0, 0, -1), tolerance=0.5)
    assert isinstance(result, PickResult)
    assert not result.truncated
    [hit] = result.hits
    assert hit == PickHit(
        object_id="drill-1",
        position=(500000.125, 7000000.5, 12.5),
        distance=31.5,
        association="vertex",
        index=4,
        values={"grade": 1.25, "rock": "basalt", "ok": True},
    )
    [sent] = _requests(fake_viewer.viewer, "pick.request")
    assert sent["target"] == {
        "kind": "ray",
        "origin": [500000.0, 7000000.0, 100.0],
        "direction": [0.0, 0.0, -1.0],
        "tolerance": 0.5,
    }
    assert sent["max_hits"] == 10


def test_pick_ray_with_no_hits(viewer):
    assert viewer.pick_ray((0, 0, 0), (1, 0, 0)) == PickResult(hits=[], truncated=False)


def test_pick_max_hits_truncates(viewer, fake_viewer):
    fake_viewer.viewer.pick_hits = [_HIT, {**_HIT, "object": "drill-2"}]
    result = viewer.pick_ray((0, 0, 0), (0, 0, -1), max_hits=1)
    assert result.truncated
    assert [hit.object_id for hit in result.hits] == ["drill-1"]


@pytest.mark.parametrize(
    "kwargs",
    [
        {"direction": (0, 0, 0)},
        {"direction": (0, 0)},
        {"max_hits": 0},
        {"max_hits": 1001},
        {"tolerance": -1.0},
        {"origin": (0, 0, float("nan"))},
    ],
)
def test_bad_ray_is_refused_before_the_send(viewer, fake_viewer, kwargs):
    arguments = {"origin": (0, 0, 0), "direction": (0, 0, -1), **kwargs}
    origin = arguments.pop("origin")
    direction = arguments.pop("direction")
    with pytest.raises(InvalidInputError):
        viewer.pick_ray(origin, direction, **arguments)
    assert _requests(fake_viewer.viewer, "pick.request") == []


def test_pick_point_uses_the_view_of_the_viewer(viewer, fake_viewer):
    fake_viewer.viewer.pick_hits = [_HIT]
    result = viewer.pick_point(120, 80)
    assert [hit.object_id for hit in result.hits] == ["drill-1"]
    [sent] = _requests(fake_viewer.viewer, "pick.request")
    assert sent["target"] == {"kind": "screen", "point": [120.0, 80.0]}
    assert "view" not in sent


def test_pick_point_with_view_and_camera(viewer, fake_viewer):
    camera = Camera(position=(0, 0, 100), target=(0, 0, 0))
    viewer.pick_point(10, 20, width=800, height=600, camera=camera)
    [sent] = _requests(fake_viewer.viewer, "pick.request")
    assert sent["view"] == {
        "width": 800,
        "height": 600,
        "camera": {"position": [0.0, 0.0, 100.0], "target": [0.0, 0.0, 0.0]},
    }


def test_pick_point_camera_needs_a_size(viewer):
    with pytest.raises(InvalidInputError, match="width"):
        viewer.pick_point(1, 1, camera=Camera(position=(0, 0, 1), target=(0, 0, 0)))


def test_pick_point_on_headless_viewer_needs_a_view(viewer, fake_viewer):
    fake_viewer.viewer.kind = "headless"
    with pytest.raises(MissingFeatureError):
        viewer.pick_point(1, 1)
    assert viewer.pick_point(1, 1, width=10, height=10).hits == []


def test_viewer_checks_the_ray_too(viewer):
    # ray_target stops a direction of length 0, so send the target directly.
    from loop_link.view import pick

    target = {"kind": "ray", "origin": [0, 0, 0], "direction": [0, 0, 0], "tolerance": None}
    with pytest.raises(InvalidInputError):
        pick(viewer._tool(), target)


def test_parse_pick_result_checks_the_hits():
    with pytest.raises(ProtocolError):
        parse_pick_result({"hits": "none"})
    with pytest.raises(ProtocolError):
        parse_pick_result({"hits": [{"object": "a", "position": [0, 0], "distance": 1}]})
    result = parse_pick_result(
        {
            "hits": [
                {
                    "object": "img",
                    "position": [1, 2, 3],
                    "distance": 2,
                    "values": [{"name": "x", "value": None}, {"value": 3}],
                }
            ]
        }
    )
    [hit] = result.hits
    assert hit.association is None and hit.index is None and hit.values == {}


# Older viewers


def test_old_viewer_has_no_screenshots(viewer, fake_viewer):
    fake_viewer.viewer.protocol_minor = 11
    with pytest.raises(MissingFeatureError):
        viewer.screenshot(8, 8)
    with pytest.raises(MissingFeatureError):
        viewer.pick_ray((0, 0, 0), (0, 0, -1))
