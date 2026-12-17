"""Find a running viewer and the token to talk to it.

The functions here only read settings files and test a socket. They never
start a program.
"""

from __future__ import annotations

import ipaddress
import json
import math
import os
import socket
import sys
import warnings
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path

from loop_link.errors import NoViewerError, TokenError

DEFAULT_PORT: int = 47615

# The viewer had the name geoviewer before the rename to loop3d (loop3d spec 114). The old names
# are read after the new names, so that a viewer of an old version is found too.
_NAME = "loop3d"
_OLD_NAME = "geoviewer"
_TOKEN_VARIABLES = ("LOOP3D_TOKEN", "GEOVIEWER_TOKEN")

_TOKEN_TEXT = "Set LOOP3D_TOKEN, or save a token in the link popup of the viewer."
_NO_VIEWER_TEXT = (
    "No viewer found. Start loop3d and turn the link on. This library never starts a viewer."
)


@dataclass(frozen=True)
class ViewerAddress:
    """The address and token of a viewer.

    Parameters
    ----------
    host : str
        The host name or IP address of the viewer.
    port : int
        The TCP port of the viewer.
    token : str
        The access token of the viewer.
    """

    host: str
    port: int
    token: str = field(repr=False)


def _is_loopback(host: str) -> bool:
    if host.lower() == "localhost":
        return True
    try:
        return ipaddress.ip_address(host).is_loopback
    except ValueError:
        return False


def _settings_dir_named(name: str) -> Path:
    if sys.platform == "win32":
        appdata = os.environ.get("APPDATA")
        base = Path(appdata) if appdata else Path.home() / "AppData" / "Roaming"
        return base / name
    return Path.home() / f".{name}"


def settings_dir() -> Path:
    r"""Return the folder where the viewer keeps its settings.

    Returns
    -------
    pathlib.Path
        ``%APPDATA%\\loop3d`` on Windows, else ``~/.loop3d``.
    """
    return _settings_dir_named(_NAME)


def settings_dirs() -> tuple[Path, ...]:
    r"""Return the settings folders to search, the new folder first.

    The viewer had the name geoviewer before the rename to loop3d. An old viewer keeps its
    settings in ``%APPDATA%\\geoviewer`` on Windows, else in ``~/.geoviewer``.

    Returns
    -------
    tuple of pathlib.Path
        The folder of :func:`settings_dir`, then the folder of the old name.
    """
    return (settings_dir(), _settings_dir_named(_OLD_NAME))


def _read_json(path: Path) -> object:
    # Return the parsed JSON, or None if the file is missing or damaged.
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def _file_token(settings: Path) -> str:
    data = _read_json(settings / "link.json")
    if isinstance(data, dict):
        token = data.get("token")
        if isinstance(token, str):
            return token
    return ""


def _resolve_token(token: str | None, folders: Sequence[Path], local: bool) -> str:
    if token:
        return token
    for variable in _TOKEN_VARIABLES:
        env_token = os.environ.get(variable)
        if env_token:
            return env_token
    # The saved token belongs to the viewer on this computer: never send it to another host.
    if local:
        for folder in folders:
            file_token = _file_token(folder)
            if file_token:
                return file_token
    raise TokenError(_TOKEN_TEXT)


def _is_alive(host: str, port: int, timeout: float) -> bool:
    try:
        sock = socket.create_connection((host, port), timeout)
    except OSError:
        return False
    sock.close()
    return True


def _instance_files(folders: Sequence[Path], host: str) -> list[Path]:
    # The instance files list the ports of the viewers on this computer only.
    if not _is_loopback(host):
        return []
    files: list[Path] = []
    for folder in folders:
        try:
            files.extend(sorted((folder / "instances").glob("*.json")))
        except OSError:
            continue
    return files


def _find_port(folders: Sequence[Path], host: str, timeout: float) -> int:
    live: list[tuple[tuple[bool, int], int]] = []
    seen: set[int] = set()
    files = _instance_files(folders, host)
    for path in files:
        data = _read_json(path)
        if not isinstance(data, dict):
            continue
        port = data.get("port")
        kind = data.get("kind")
        focused = data.get("focused", 0)
        if isinstance(focused, bool) or not isinstance(focused, (int, float)):
            focused = 0
        if not math.isfinite(focused):
            focused = 0
        if not isinstance(port, int) or isinstance(port, bool) or not isinstance(kind, str):
            continue
        # A copied old folder can list the same port as the new folder.
        if port in seen:
            continue
        seen.add(port)
        if _is_alive(host, port, timeout):
            live.append(((kind != "window", -focused), port))
    if live:
        live.sort(key=lambda item: item[0])
        return live[0][1]
    if _is_alive(host, DEFAULT_PORT, timeout):
        return DEFAULT_PORT
    raise NoViewerError(_NO_VIEWER_TEXT)


def find_viewer(
    *,
    port: int | None = None,
    token: str | None = None,
    host: str = "127.0.0.1",
    settings: Path | None = None,
    timeout: float = 0.5,
) -> ViewerAddress:
    """Find a running viewer and the token for it.

    Parameters
    ----------
    port : int, optional
        The port of the viewer. If given, it is returned as given: the
        function does not check it and does not read the instance files.
    token : str, optional
        The access token. If not given, the function reads the
        ``LOOP3D_TOKEN`` environment variable, then the old
        ``GEOVIEWER_TOKEN`` variable, then ``link.json`` of each settings
        folder. For a host that is not loopback, it does not read ``link.json``.
    host : str
        The host of the viewer. For a host that is not loopback, the function
        does not read the instance files and gives a warning, because the link
        is not encrypted.
    settings : pathlib.Path, optional
        The settings folder. If not given, the function searches the folders of
        :func:`settings_dirs`.
    timeout : float
        The time in seconds to wait for each connection test.

    Returns
    -------
    ViewerAddress
        The host, port and token of the viewer.

    Raises
    ------
    TokenError
        If no token is available.
    NoViewerError
        If no viewer is running.
    """
    folders = (settings,) if settings is not None else settings_dirs()
    local = _is_loopback(host)
    if not local:
        warnings.warn(
            f"The link to {host} is not encrypted: the token and the data are sent in plain text.",
            UserWarning,
            stacklevel=2,
        )
    resolved = _resolve_token(token, folders, local)
    if port is not None:
        return ViewerAddress(host=host, port=port, token=resolved)
    return ViewerAddress(host=host, port=_find_port(folders, host, timeout), token=resolved)
