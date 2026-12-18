"""Tool commands, screenshots and picks of the viewer (loop3d spec 035).

The viewer has about 135 tool commands: slices, view presets, the view, panels, the window
and more. :func:`list_commands` gives their names and input schemas, and :func:`run_command`
runs any of them. :func:`take_screenshot` gives an image of the view, and :func:`pick` gives
the objects at a screen point or along a ray.
"""

from __future__ import annotations

import math
import numbers
import struct
import threading
import zlib
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np

from loop_link import encode, protocol
from loop_link.commands import check_number, check_text
from loop_link.errors import InvalidInputError, ViewerRefusedError
from loop_link.protocol import Frame, ProtocolError

if TYPE_CHECKING:
    from loop_link.tool import ToolConnection

__all__ = [
    "MAX_IMAGE_SIDE",
    "MAX_PICK_HITS",
    "Camera",
    "CommandInfo",
    "PickHit",
    "PickResult",
    "Screenshot",
    "encode_png",
    "list_commands",
    "parse_command_info",
    "parse_pick_result",
    "parse_screenshot",
    "pick",
    "ray_target",
    "run_command",
    "screen_target",
    "take_screenshot",
]

_COMMAND_FEATURE = "tool commands (loop3d protocol 1.11)"
_VIEW_FEATURE = "screenshots and picks (loop3d protocol 1.12)"
_VIEW_VERSION: dict[str, int] = {"major": 1, "minor": 12}
_PROJECTIONS = ("perspective", "orthographic")
_ASSOCIATIONS = ("vertex", "cell", "interval", "sample")

#: The largest side of a screenshot, in pixels.
MAX_IMAGE_SIDE = 8192
#: The largest number of hits of one pick.
MAX_PICK_HITS = 1000


@dataclass(frozen=True)
class CommandInfo:
    """The description of one tool command of the viewer.

    Parameters
    ----------
    name : str
        The name of the command, for example ``"slice.add"``.
    description : str
        One sentence that tells what the command does.
    needs_window : bool
        ``True`` when the command needs a viewer window. A headless viewer refuses it.
    tool_available : bool
        ``True`` when a tool can run the command.
    unavailable_reason : str or None
        The reason that a tool cannot run the command, or ``None``.
    input_schema : dict
        The JSON Schema of the input of the command.
    result_schema : dict
        The JSON Schema of the result of the command.
    long : bool
        ``True`` for a long command. A long command sends progress, and its result can
        come later.
    """

    name: str
    description: str
    needs_window: bool
    tool_available: bool
    unavailable_reason: str | None
    input_schema: dict[str, Any] = field(repr=False)
    result_schema: dict[str, Any] = field(repr=False)
    long: bool = False


@dataclass(frozen=True)
class Camera:
    """A camera in true world coordinates.

    Parameters
    ----------
    position : sequence of float
        The position of the camera, three values.
    target : sequence of float
        The point that the camera looks at, three values.
    projection : str, optional
        ``"perspective"`` or ``"orthographic"``. The default is the projection of the view.
    height : float, optional
        The visible height in metres of an orthographic camera. It must be more than 0.
    """

    position: Sequence[float]
    target: Sequence[float]
    projection: str | None = None
    height: float | None = None

    def to_json(self) -> dict[str, Any]:
        """Return the camera as the ``camera`` body of the protocol.

        Returns
        -------
        dict
            The body.

        Raises
        ------
        loop_link.errors.InvalidInputError
            A value is not valid.
        """
        body: dict[str, Any] = {
            "position": _point(self.position, "camera.position"),
            "target": _point(self.target, "camera.target"),
        }
        if self.projection is not None:
            if self.projection not in _PROJECTIONS:
                raise InvalidInputError(
                    f"'camera.projection' must be one of {', '.join(_PROJECTIONS)}. "
                    f"Got {self.projection!r}."
                )
            body["projection"] = self.projection
        if self.height is not None:
            height = check_number(self.height, "camera.height")
            if height <= 0:
                raise InvalidInputError(f"'camera.height' must be more than 0. Got {height}.")
            body["height"] = height
        return body


@dataclass(frozen=True)
class Screenshot:
    """An image of the view.

    Parameters
    ----------
    image : numpy.ndarray
        The pixels, ``uint8`` with the shape ``(height, width, 4)``. The channels are
        sRGB red, green, blue and alpha, not premultiplied. The first row is the top row.
    see_through_incomplete : bool
        ``True`` when the image does not have all the see-through layers.
    """

    image: np.ndarray = field(repr=False)
    see_through_incomplete: bool = False

    @property
    def width(self) -> int:
        """The width of the image in pixels."""
        return int(self.image.shape[1])

    @property
    def height(self) -> int:
        """The height of the image in pixels."""
        return int(self.image.shape[0])

    def to_png(self) -> bytes:
        """Return the image as PNG bytes. No extra package is necessary.

        Returns
        -------
        bytes
            The PNG file.
        """
        return encode_png(self.image)

    def save(self, path: str | Path) -> Path:
        """Write the image to a PNG file.

        Parameters
        ----------
        path : str or pathlib.Path
            The file to write. The function replaces a file that exists.

        Returns
        -------
        pathlib.Path
            The path of the file.
        """
        target = Path(path)
        target.write_bytes(self.to_png())
        return target


@dataclass(frozen=True)
class PickHit:
    """One object that a pick found.

    Parameters
    ----------
    object_id : str
        The identifier of the object.
    position : tuple of float
        The true world coordinates of the hit.
    distance : float
        The distance from the start of the ray to the hit.
    association : str or None
        The part of the object of the hit: ``"vertex"``, ``"cell"``, ``"interval"`` or
        ``"sample"``. ``None`` when the object has no data location.
    index : int or None
        The index of the hit in its association, or ``None``.
    values : dict
        The values of the data arrays at the hit, by name. A value is a number, a text or
        a boolean.
    """

    object_id: str
    position: tuple[float, float, float]
    distance: float
    association: str | None = None
    index: int | None = None
    values: dict[str, float | str | bool] = field(default_factory=dict)


@dataclass(frozen=True)
class PickResult:
    """The result of a pick.

    Parameters
    ----------
    hits : list of PickHit
        The hits, nearest first. An empty list means that the pick found nothing.
    truncated : bool
        ``True`` when more hits exist than ``max_hits``.
    """

    hits: list[PickHit]
    truncated: bool = False


# -- input checks --------------------------------------------------------------


def _point(value: object, name: str) -> list[float]:
    """Return three finite numbers as a list."""
    if isinstance(value, (str, bytes)) or not isinstance(value, Sequence) or len(value) != 3:
        raise InvalidInputError(f"'{name}' must be three numbers. Got {value!r}.")
    return [check_number(item, name) for item in value]


def _int_in(value: object, name: str, low: int, high: int) -> int:
    """Return an integer in a range."""
    if isinstance(value, bool) or not isinstance(value, numbers.Integral):
        raise InvalidInputError(f"'{name}' must be an integer. Got {value!r}.")
    number = int(value)
    if not low <= number <= high:
        raise InvalidInputError(f"'{name}' must be from {low} to {high}. Got {number}.")
    return number


def _size(width: object, height: object) -> dict[str, int]:
    """Return the ``width`` and ``height`` fields of a request. Both or none must be given."""
    if (width is None) != (height is None):
        raise InvalidInputError("Give both 'width' and 'height', or give neither.")
    if width is None:
        return {}
    return {
        "width": _int_in(width, "width", 1, MAX_IMAGE_SIDE),
        "height": _int_in(height, "height", 1, MAX_IMAGE_SIDE),
    }


# -- commands ------------------------------------------------------------------


def parse_command_info(entry: object) -> CommandInfo:
    """Read one entry of a ``commands`` frame.

    Parameters
    ----------
    entry : mapping
        The entry.

    Returns
    -------
    CommandInfo
        The description of the command.

    Raises
    ------
    loop_link.protocol.ProtocolError
        The entry is not valid.
    """
    if not isinstance(entry, Mapping) or not isinstance(entry.get("name"), str):
        raise ProtocolError("The viewer sent a command description that is not valid.")
    reason = entry.get("unavailable_reason")
    input_schema = entry.get("input_schema")
    result_schema = entry.get("result_schema")
    return CommandInfo(
        name=entry["name"],
        description=str(entry.get("description", "")),
        needs_window=bool(entry.get("needs_window", False)),
        tool_available=bool(entry.get("tool_available", True)),
        unavailable_reason=reason if isinstance(reason, str) else None,
        input_schema=dict(input_schema) if isinstance(input_schema, Mapping) else {},
        result_schema=dict(result_schema) if isinstance(result_schema, Mapping) else {},
        long=bool(entry.get("long", False)),
    )


def list_commands(tool: ToolConnection) -> list[CommandInfo]:
    """Ask the viewer for its tool commands.

    Parameters
    ----------
    tool : loop_link.tool.ToolConnection
        The tool connection.

    Returns
    -------
    list of CommandInfo
        The commands, in the order of the viewer.

    Raises
    ------
    loop_link.protocol.ProtocolError
        The reply is not valid.
    """
    frame = tool.request(
        lambda number: encode.commands_list_frame(number),
        until=("commands",),
        feature=_COMMAND_FEATURE,
    )
    entries = frame.header.get("commands")
    if not isinstance(entries, list):
        raise ProtocolError("The viewer sent a command list that is not valid.")
    return [parse_command_info(entry) for entry in entries]


def run_command(
    tool: ToolConnection,
    name: str,
    input: Mapping[str, Any] | None = None,
    *,
    timeout: float | None = None,
    progress: Callable[[float], None] | None = None,
    cancel: threading.Event | None = None,
) -> dict[str, Any]:
    """Run one tool command and return its result.

    Parameters
    ----------
    tool : loop_link.tool.ToolConnection
        The tool connection.
    name : str
        The name of the command.
    input : mapping, optional
        The input of the command, JSON values. The default is no input.
    timeout : float, optional
        The time in seconds to wait for each reply frame.
    progress : callable, optional
        Called with the fraction of each progress frame of a long command.
    cancel : threading.Event, optional
        When it is set, the command is cancelled.

    Returns
    -------
    dict
        The result of the command. A command that changes the viewer usually gives
        ``{"status": "done"}``. A command that reads gives its data.

    Raises
    ------
    loop_link.errors.InvalidInputError
        The name or the input is not valid, the viewer has no command with this name, or
        the viewer refused the command.
    loop_link.protocol.ProtocolError
        The input has a value that JSON cannot store, or the result is not valid.
    """
    name = check_text(name, "name")
    body = {} if input is None else input
    if not isinstance(body, Mapping):
        raise InvalidInputError(f"'input' must be a mapping. Got {type(body).__name__}.")
    try:
        frame = tool.request(
            lambda number: encode.command_frame(number, name, body),
            until=("command.result",),
            feature=_COMMAND_FEATURE,
            progress=progress,
            cancel=cancel,
            timeout=timeout,
        )
    except ViewerRefusedError as error:
        codes = {refusal.code for refusal in error.refusals}
        if "unknown_command" in codes:
            raise InvalidInputError(
                f"The viewer has no command '{name}'. Use list_commands() to see the names."
            ) from error
        raise
    result = frame.header.get("result")
    if not isinstance(result, Mapping):
        raise ProtocolError("The viewer sent a command result that is not valid.")
    if result.get("status") == "refused":
        raise InvalidInputError(
            f"The viewer refused the command '{name}': {result.get('text', '')}"
        )
    return dict(result)


# -- screenshots ---------------------------------------------------------------


def take_screenshot(
    tool: ToolConnection,
    width: int | None = None,
    height: int | None = None,
    camera: Camera | None = None,
    *,
    timeout: float | None = None,
) -> Screenshot:
    """Ask the viewer for an image of the view.

    Parameters
    ----------
    tool : loop_link.tool.ToolConnection
        The tool connection.
    width, height : int, optional
        The size of the image in pixels, from 1 to 8192. Give both or neither. The
        default is the size of the view.
    camera : Camera, optional
        The camera of the image. The default is the camera of the view. The view does
        not change.
    timeout : float, optional
        The time in seconds to wait for the image.

    Returns
    -------
    Screenshot
        The image.

    Raises
    ------
    loop_link.errors.InvalidInputError
        An argument is not valid.
    loop_link.errors.ViewerRefusedError
        The viewer could not make the image, for example ``too_large`` or ``no_gpu``.
    loop_link.protocol.ProtocolError
        The reply is not valid.
    """
    header: dict[str, Any] = {"type": "screenshot.request", **_size(width, height)}
    if camera is not None:
        header["camera"] = camera.to_json()
    frame = tool.request(
        lambda number: protocol.encode_frame({**header, "request": number}, version=_VIEW_VERSION),
        until=("screenshot.result",),
        feature=_VIEW_FEATURE,
        timeout=timeout,
    )
    return parse_screenshot(frame)


def parse_screenshot(frame: Frame) -> Screenshot:
    """Read a ``screenshot.result`` frame.

    Parameters
    ----------
    frame : loop_link.protocol.Frame
        The frame.

    Returns
    -------
    Screenshot
        The image.

    Raises
    ------
    loop_link.protocol.ProtocolError
        The frame has no valid image.
    """
    image = frame.buffers.get("image")
    if (
        image is None
        or image.dtype != np.uint8
        or image.ndim != 3
        or image.shape[2] != 4
        or image.shape[0] != frame.header.get("height")
        or image.shape[1] != frame.header.get("width")
    ):
        raise ProtocolError("The viewer sent a screenshot that is not valid.")
    return Screenshot(
        image=image,
        see_through_incomplete=bool(frame.header.get("see_through_incomplete", False)),
    )


def encode_png(image: np.ndarray) -> bytes:
    """Return an RGBA image as PNG bytes.

    Parameters
    ----------
    image : numpy.ndarray
        ``uint8`` pixels with the shape ``(height, width, 4)``.

    Returns
    -------
    bytes
        The PNG file.
    """
    pixels = np.ascontiguousarray(image, dtype=np.uint8)
    height, width = pixels.shape[:2]
    # Each row starts with the filter type 0 (no filter).
    rows = np.zeros((height, width * 4 + 1), dtype=np.uint8)
    rows[:, 1:] = pixels.reshape(height, width * 4)

    def chunk(kind: bytes, data: bytes) -> bytes:
        return (
            struct.pack(">I", len(data))
            + kind
            + data
            + struct.pack(">I", zlib.crc32(kind + data) & 0xFFFFFFFF)
        )

    # Bit depth 8, colour type 6 (RGBA), default compression, filter and no interlace.
    ihdr = struct.pack(">IIBBBBB", width, height, 8, 6, 0, 0, 0)
    return (
        b"\x89PNG\r\n\x1a\n"
        + chunk(b"IHDR", ihdr)
        + chunk(b"IDAT", zlib.compress(rows.tobytes(), 6))
        + chunk(b"IEND", b"")
    )


# -- picks ---------------------------------------------------------------------


def pick(
    tool: ToolConnection,
    target: Mapping[str, Any],
    *,
    max_hits: int = 10,
    view: Mapping[str, Any] | None = None,
    timeout: float | None = None,
) -> PickResult:
    """Ask the viewer for the objects at a target.

    Parameters
    ----------
    tool : loop_link.tool.ToolConnection
        The tool connection.
    target : mapping
        The ``target`` body of the protocol: a ``screen`` or a ``ray`` target.
    max_hits : int
        The largest number of hits, from 1 to 1000.
    view : mapping, optional
        The ``view`` body for a screen target.
    timeout : float, optional
        The time in seconds to wait for the reply.

    Returns
    -------
    PickResult
        The hits, nearest first.

    Raises
    ------
    loop_link.errors.InvalidInputError
        An argument is not valid.
    loop_link.protocol.ProtocolError
        The reply is not valid.
    """
    header: dict[str, Any] = {
        "type": "pick.request",
        "target": dict(target),
        "max_hits": _int_in(max_hits, "max_hits", 1, MAX_PICK_HITS),
    }
    if view is not None:
        header["view"] = dict(view)
    frame = tool.request(
        lambda number: protocol.encode_frame({**header, "request": number}, version=_VIEW_VERSION),
        until=("pick.result",),
        feature=_VIEW_FEATURE,
        timeout=timeout,
    )
    return parse_pick_result(frame.header)


def ray_target(
    origin: Sequence[float], direction: Sequence[float], tolerance: float | None = None
) -> dict[str, Any]:
    """Return a ``ray`` target.

    Parameters
    ----------
    origin : sequence of float
        The start of the ray in true world coordinates.
    direction : sequence of float
        The direction of the ray. Its length must not be 0.
    tolerance : float, optional
        The distance in metres from the ray at which a hit counts.

    Returns
    -------
    dict
        The target.

    Raises
    ------
    loop_link.errors.InvalidInputError
        An argument is not valid.
    """
    ray_direction = _point(direction, "direction")
    if not any(ray_direction):
        raise InvalidInputError("'direction' must not have the length 0.")
    if tolerance is not None:
        tolerance = check_number(tolerance, "tolerance")
        if tolerance < 0:
            raise InvalidInputError(f"'tolerance' must not be less than 0. Got {tolerance}.")
    return {
        "kind": "ray",
        "origin": _point(origin, "origin"),
        "direction": ray_direction,
        "tolerance": tolerance,
    }


def screen_target(
    x: float,
    y: float,
    width: int | None = None,
    height: int | None = None,
    camera: Camera | None = None,
) -> tuple[dict[str, Any], dict[str, Any] | None]:
    """Return a ``screen`` target and its view.

    Parameters
    ----------
    x, y : float
        The point in pixels from the top left corner.
    width, height : int, optional
        The size of the view in pixels. Give both or neither. The default is the view of
        the viewer.
    camera : Camera, optional
        The camera. It needs ``width`` and ``height``.

    Returns
    -------
    tuple of dict
        The target, and the view or ``None``.

    Raises
    ------
    loop_link.errors.InvalidInputError
        An argument is not valid.
    """
    target = {"kind": "screen", "point": [check_number(x, "x"), check_number(y, "y")]}
    size = _size(width, height)
    if not size:
        if camera is not None:
            raise InvalidInputError("Give 'width' and 'height' with 'camera'.")
        return target, None
    view: dict[str, Any] = dict(size)
    if camera is not None:
        view["camera"] = camera.to_json()
    return target, view


def _finite(value: object) -> bool:
    """Return ``True`` for a finite number that is not a boolean."""
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def parse_pick_result(header: Mapping[str, Any]) -> PickResult:
    """Read the header of a ``pick.result`` frame.

    Parameters
    ----------
    header : mapping
        The header.

    Returns
    -------
    PickResult
        The hits.

    Raises
    ------
    loop_link.protocol.ProtocolError
        The header is not valid.
    """
    raw_hits = header.get("hits", [])
    if not isinstance(raw_hits, list):
        raise ProtocolError("The viewer sent pick hits that are not a list.")
    hits = []
    for raw in raw_hits:
        if not isinstance(raw, Mapping):
            raise ProtocolError("The viewer sent a pick hit that is not valid.")
        position = raw.get("position")
        if (
            not isinstance(raw.get("object"), str)
            or not isinstance(position, list)
            or len(position) != 3
            or not all(_finite(item) for item in position)
            or not _finite(raw.get("distance"))
        ):
            raise ProtocolError("The viewer sent a pick hit that is not valid.")
        association = raw.get("association")
        index = raw.get("index")
        values: dict[str, float | str | bool] = {}
        for item in raw.get("values") or []:
            if isinstance(item, Mapping) and isinstance(item.get("name"), str):
                value = item.get("value")
                if isinstance(value, (bool, str)) or _finite(value):
                    values[item["name"]] = value
        hits.append(
            PickHit(
                object_id=raw["object"],
                position=(float(position[0]), float(position[1]), float(position[2])),
                distance=float(raw["distance"]),
                association=association if association in _ASSOCIATIONS else None,
                index=index if isinstance(index, int) and not isinstance(index, bool) else None,
                values=values,
            )
        )
    return PickResult(hits=hits, truncated=bool(header.get("truncated", False)))
