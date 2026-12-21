"""Tests of the ``loop-link`` command."""

from __future__ import annotations

import io
import os
import socket
import subprocess
import sys
from pathlib import Path

import pytest

from loop_link.cli import main
from loop_link.version import __version__


@pytest.fixture(autouse=True)
def _keep_argv_and_path(monkeypatch):
    # ``run`` changes sys.argv and sys.path, as ``python script.py`` does.
    monkeypatch.setattr(sys, "argv", list(sys.argv))
    monkeypatch.setattr(sys, "path", list(sys.path))


def _free_port() -> int:
    sock = socket.socket()
    sock.bind(("127.0.0.1", 0))
    port = sock.getsockname()[1]
    sock.close()
    return port


# check


def test_check_prints_the_link_state(fake_viewer, capsys):
    assert main(["check", "--port", str(fake_viewer.viewer.port), "--timeout", "3"]) == 0
    out = capsys.readouterr().out
    assert f"viewer: 127.0.0.1:{fake_viewer.viewer.port}" in out
    assert "crs: EPSG:28350" in out
    assert "objects: 0" in out
    assert "tool commands: " in out
    assert out.rstrip().endswith("link: ok")


def test_check_without_a_viewer_gives_exit_code_1(monkeypatch, capsys):
    monkeypatch.setenv("LOOP3D_TOKEN", "secret")
    assert main(["check", "--port", str(_free_port()), "--timeout", "1"]) == 1
    assert capsys.readouterr().err.startswith("loop-link: ")


def test_check_without_a_token_gives_token_error(monkeypatch, tmp_path, capsys):
    monkeypatch.delenv("LOOP3D_TOKEN", raising=False)
    monkeypatch.delenv("GEOVIEWER_TOKEN", raising=False)
    monkeypatch.setattr("loop_link.discovery.settings_dirs", lambda: (tmp_path,))
    assert main(["check", "--port", "1"]) == 1
    assert "TokenError" in capsys.readouterr().err


# run


def test_run_a_script_with_arguments(tmp_path, capsys):
    (tmp_path / "helper.py").write_text("VALUE = 7\n", encoding="utf-8")
    script = tmp_path / "script.py"
    script.write_text(
        "import sys\n"
        "import loop_link\n"
        "import helper\n"
        "assert __name__ == '__main__'\n"
        "print(sys.argv[1:], helper.VALUE, loop_link.Viewer.__name__)\n",
        encoding="utf-8",
    )
    assert main(["run", str(script), "a", "--flag"]) == 0
    assert capsys.readouterr().out.strip() == "['a', '--flag'] 7 Viewer"


def test_run_code_from_stdin(monkeypatch, capsys):
    code = "import sys\nfrom loop_link import Points\nprint(sys.argv, Points.__name__)\n"
    monkeypatch.setattr(sys, "stdin", io.StringIO(code))
    assert main(["run", "-", "x"]) == 0
    assert capsys.readouterr().out.strip() == "['-', 'x'] Points"


def test_run_keeps_the_traceback_of_a_script_error(tmp_path):
    script = tmp_path / "bad.py"
    script.write_text("from loop_link.errors import NoViewerError\nraise NoViewerError()\n")
    from loop_link.errors import NoViewerError

    with pytest.raises(NoViewerError):
        main(["run", str(script)])


def test_run_gives_the_exit_code_of_the_script(tmp_path):
    script = tmp_path / "exit.py"
    script.write_text("raise SystemExit(3)\n", encoding="utf-8")
    with pytest.raises(SystemExit) as error:
        main(["run", str(script)])
    assert error.value.code == 3


# version and python -m


def test_version(capsys):
    with pytest.raises(SystemExit) as error:
        main(["--version"])
    assert error.value.code == 0
    assert capsys.readouterr().out.strip() == f"loop-link {__version__}"


def test_python_m_loop_link():
    source = str(Path(__file__).resolve().parents[1] / "src")
    env = dict(os.environ, PYTHONPATH=source + os.pathsep + os.environ.get("PYTHONPATH", ""))
    result = subprocess.run(
        [sys.executable, "-m", "loop_link", "run", "-"],
        input="print('ok')\n",
        capture_output=True,
        text=True,
        env=env,
        check=False,
        timeout=60,
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "ok"
