"""Tags and notes of the objects in the viewer (loop3d spec 124).

The viewer keeps the tags and the notes in the scene file. They are tool commands: the
data connection does not send them.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from loop_link import encode
from loop_link.commands import check_rgb, check_text, raise_for_command_result
from loop_link.errors import InvalidInputError, MissingFeatureError, ViewerRefusedError
from loop_link.protocol import ProtocolError

if TYPE_CHECKING:
    from loop_link.tool import ToolConnection

__all__ = [
    "NOTE_MAX_CHARS",
    "TAG_NAME_MAX_CHARS",
    "Tag",
    "check_ids",
    "check_tag_name",
    "colour_text",
    "note_text",
    "parse_colour_text",
    "parse_names",
    "parse_note",
    "parse_tag_list",
    "run_reply",
]

_FEATURE = "tags and notes (loop3d spec 124)"
# The limits of the viewer (loop3d-scene annotation.rs).
TAG_NAME_MAX_CHARS = 32
NOTE_MAX_CHARS = 100_000
_COLOUR_TEXT = re.compile(r"#[0-9a-fA-F]{6}")


@dataclass(frozen=True)
class Tag:
    """One tag of the scene.

    Parameters
    ----------
    name : str
        The name of the tag. Two names that differ only by case are the same tag.
    colour : tuple of int
        The colour of the tag as red, green and blue values from 0 to 255.
    objects : int
        The number of objects that have the tag. A tag with no objects stays in the list.
    """

    name: str
    colour: tuple[int, int, int]
    objects: int


def check_tag_name(value: object, name: str = "name") -> str:
    """Check a tag name and return it without the spaces at its ends.

    Parameters
    ----------
    value : str
        The tag name.
    name : str
        The name of the argument, for the error message.

    Returns
    -------
    str
        The name without the spaces at its ends.

    Raises
    ------
    loop_link.errors.InvalidInputError
        The name is not a text, is empty, or has more than 32 characters.
    """
    text = check_text(value, name).strip()
    if not text:
        raise InvalidInputError(f"'{name}' must be a tag name that is not empty.")
    if len(text) > TAG_NAME_MAX_CHARS:
        raise InvalidInputError(
            f"'{name}' must have at most {TAG_NAME_MAX_CHARS} characters. Got {len(text)}."
        )
    return text


def check_ids(value: object, name: str = "object_ids") -> list[str]:
    """Check one object id or a list of object ids.

    Parameters
    ----------
    value : str or iterable of str
        One id, or the ids.
    name : str
        The name of the argument, for the error message.

    Returns
    -------
    list of str
        The ids. The list is not empty.

    Raises
    ------
    loop_link.errors.InvalidInputError
        The value is not a text or a list of texts, or it is empty.
    """
    if isinstance(value, str):
        return [check_text(value, name)]
    if isinstance(value, bytes) or not isinstance(value, Iterable):
        raise InvalidInputError(f"'{name}' must be an id or a list of ids. Got {value!r}.")
    ids = [check_text(item, name) for item in value]
    if not ids:
        raise InvalidInputError(f"'{name}' must contain at least one id.")
    return ids


def colour_text(value: object, name: str = "colour") -> str:
    """Return the ``#rrggbb`` text of three integers from 0 to 255.

    Parameters
    ----------
    value : sequence of int
        The red, green and blue values.
    name : str
        The name of the argument, for the error message.

    Returns
    -------
    str
        The colour as ``#rrggbb``.

    Raises
    ------
    loop_link.errors.InvalidInputError
        The value is not three integers from 0 to 255.
    """
    red, green, blue = check_rgb(value, name)
    return f"#{red:02x}{green:02x}{blue:02x}"


def parse_colour_text(value: object) -> tuple[int, int, int]:
    """Return the red, green and blue values of a ``#rrggbb`` text from the viewer.

    Raises
    ------
    loop_link.protocol.ProtocolError
        The value is not a ``#rrggbb`` text.
    """
    if not isinstance(value, str) or not _COLOUR_TEXT.fullmatch(value):
        raise ProtocolError(f"The viewer sent a tag colour that is not valid: {value!r}.")
    number = int(value[1:], 16)
    return ((number >> 16) & 0xFF, (number >> 8) & 0xFF, number & 0xFF)


def parse_tag_list(result: Mapping[str, Any]) -> list[Tag]:
    """Read the reply of ``tag.list``.

    Raises
    ------
    loop_link.protocol.ProtocolError
        The reply is not a list of tags.
    """
    entries = result.get("tags")
    if not isinstance(entries, list):
        raise ProtocolError("The viewer sent a tag list that is not valid.")
    tags = []
    for entry in entries:
        if not isinstance(entry, Mapping) or not isinstance(entry.get("name"), str):
            raise ProtocolError("The viewer sent a tag that is not valid.")
        count = entry.get("objects")
        if isinstance(count, bool) or not isinstance(count, int) or count < 0:
            raise ProtocolError("The viewer sent a tag object count that is not valid.")
        tags.append(Tag(entry["name"], parse_colour_text(entry.get("colour")), count))
    return tags


def parse_names(result: Mapping[str, Any]) -> list[str]:
    """Read the reply of ``tag.get``.

    Raises
    ------
    loop_link.protocol.ProtocolError
        The reply is not a list of texts.
    """
    names = result.get("tags")
    if not isinstance(names, list) or not all(isinstance(item, str) for item in names):
        raise ProtocolError("The viewer sent object tags that are not valid.")
    return list(names)


def parse_note(result: Mapping[str, Any]) -> str:
    """Read the reply of ``note.get``. An object with no note gives ``""``.

    Raises
    ------
    loop_link.protocol.ProtocolError
        The note is not a text.
    """
    note = result.get("note")
    if note is None:
        return ""
    if not isinstance(note, str):
        raise ProtocolError("The viewer sent a note that is not a text.")
    return note


def run_reply(
    tool: ToolConnection,
    command: str,
    input: Mapping[str, Any],
    *,
    object_id: str | None = None,
    timeout: float | None = None,
) -> Mapping[str, Any]:
    """Send one tag or note command and return its reply.

    A read command gives a reply with no ``status``, for example ``{"tags": [...]}``. A
    command that changes the scene gives ``{"status": "done"}``.

    Parameters
    ----------
    tool : loop_link.tool.ToolConnection
        The tool connection.
    command : str
        The name of the command.
    input : mapping
        The input of the command.
    object_id : str, optional
        The identifier of the object that the command is about, for error messages.
    timeout : float, optional
        The time in seconds to wait for the next frame.

    Returns
    -------
    mapping
        The ``result`` body.

    Raises
    ------
    loop_link.errors.InvalidInputError
        The viewer refused the command, for example for an object or a tag that does not
        exist.
    loop_link.errors.MissingFeatureError
        The viewer does not know the command. It is older than loop3d spec 124.
    loop_link.protocol.ProtocolError
        The result is not valid.
    """
    try:
        frame = tool.request(
            lambda number: encode.command_frame(number, command, input),
            until=("command.result",),
            feature=_FEATURE,
            object_id=object_id,
            timeout=timeout,
        )
    except ViewerRefusedError as error:
        if any(refusal.code == "unknown_command" for refusal in error.refusals):
            raise MissingFeatureError(_FEATURE) from error
        raise
    result = frame.header.get("result")
    if not isinstance(result, Mapping):
        raise ProtocolError("The viewer sent a command result that is not valid.")
    if "status" in result:
        raise_for_command_result(result, command=command)
    return result


def note_text(value: object) -> str:
    """Check the text of a note. An empty text removes the note.

    Raises
    ------
    loop_link.errors.InvalidInputError
        The value is not a text, or it has more than 100 000 characters.
    """
    if not isinstance(value, str):
        raise InvalidInputError(f"'text' must be a text. Got {value!r}.")
    if len(value) > NOTE_MAX_CHARS:
        raise InvalidInputError(f"'text' must have at most {NOTE_MAX_CHARS} characters.")
    return value
