"""The ``loop-link`` command.

The command makes loop-link usable as a uv tool (``uv tool install loop-link``). A uv tool has
its own Python environment, so ``loop-link run`` runs a script with that Python: the script can
import ``loop_link`` from any folder, also when the project environment does not have it.

Usage::

    loop-link check                 # find the viewer and test the link
    loop-link run script.py [ARGS]  # run a Python script that uses loop_link
    loop-link run - [ARGS]          # run the Python code from stdin
    loop-link --version
"""

from __future__ import annotations

import argparse
import os
import runpy
import sys
from collections.abc import Sequence

from loop_link import discovery
from loop_link.errors import LoopLinkError, MissingFeatureError
from loop_link.version import __version__

__all__ = ["main"]


def _check(args: argparse.Namespace) -> int:
    """Find the viewer, connect, and print what the link can do."""
    from loop_link.viewer import Viewer

    address = discovery.find_viewer(port=args.port, host=args.host, timeout=args.timeout)
    print(f"viewer: {address.host}:{address.port}")
    with Viewer(
        port=address.port, token=address.token, host=address.host, timeout=args.timeout
    ) as viewer:
        print(f"crs: {viewer.scene_crs or '(none)'}")
        print("origin: " + ", ".join(repr(value) for value in viewer.scene_origin))
        print(f"objects: {len(viewer.inventory())}")
        try:
            count = len(viewer.list_commands())
        except MissingFeatureError as error:
            print(f"tool commands: not available ({error})")
        else:
            print(f"tool commands: {count}")
    print("link: ok")
    return 0


def _run(args: argparse.Namespace) -> int:
    """Run a script, or the code from stdin, as ``__main__``.

    As ``python script.py`` does, the folder of the script (for stdin, the current folder) is
    the first entry of ``sys.path``, so the script can import the modules next to it.
    """
    sys.argv = [args.script, *args.args]
    if args.script == "-":
        sys.path.insert(0, "")
        code = sys.stdin.read()
        namespace = {"__name__": "__main__", "__file__": "<stdin>"}
        exec(compile(code, "<stdin>", "exec"), namespace)  # noqa: S102
    else:
        sys.path.insert(0, os.path.dirname(os.path.abspath(args.script)))
        runpy.run_path(args.script, run_name="__main__")
    return 0


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="loop-link",
        description="Send geoscience data to the loop3d viewer and control it from Python.",
    )
    parser.add_argument("--version", action="version", version=f"loop-link {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)

    check = commands.add_parser("check", help="find the viewer and test the link")
    check.add_argument("--port", type=int, help="the port of the viewer (default: find it)")
    check.add_argument("--host", default="127.0.0.1", help="the host of the viewer")
    check.add_argument("--timeout", type=float, default=5.0, help="seconds to wait")
    check.set_defaults(handler=_check)

    run = commands.add_parser(
        "run",
        help="run a Python script with the Python of loop-link",
        description="Run a Python script with the Python environment of loop-link. "
        "Give '-' to read the code from stdin.",
    )
    run.add_argument("script", help="the path of the script, or '-' for stdin")
    run.add_argument("args", nargs=argparse.REMAINDER, help="arguments for the script")
    run.set_defaults(handler=_run)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Run the ``loop-link`` command.

    Parameters
    ----------
    argv : sequence of str, optional
        The arguments, without the program name. The default is ``sys.argv[1:]``.

    Returns
    -------
    int
        The exit code: 0 when the command worked, 1 when ``check`` gives a loop-link error.
        An error in a script of ``run`` goes up with its traceback.
    """
    args = _parser().parse_args(argv)
    if args.command == "run":
        # An error in the script keeps its full traceback.
        return args.handler(args)
    try:
        return args.handler(args)
    except LoopLinkError as error:
        name = type(error).__name__
        print(f"loop-link: {name}: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
