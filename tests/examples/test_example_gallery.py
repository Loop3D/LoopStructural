"""Run every example script without a display (FR-008, SC-005)."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
EXAMPLES = sorted((REPO / "examples").glob("*/plot_*.py"))


def run_example(
    path: Path, cwd: Path, timeout: float = 3600.0
) -> subprocess.CompletedProcess:
    """Run one example script in a separate process.

    Parameters
    ----------
    path : Path
        The example script to run.
    cwd : Path
        The working directory of the process.
    timeout : float
        The time limit in seconds.

    Returns
    -------
    subprocess.CompletedProcess
        The finished process with captured output.
    """
    env = {**os.environ, "MPLBACKEND": "Agg", "PYVISTA_OFF_SCREEN": "true"}
    return subprocess.run(
        [sys.executable, str(path)],
        cwd=cwd,
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


@pytest.mark.example_gallery
@pytest.mark.parametrize(
    "path",
    EXAMPLES,
    ids=[str(p.relative_to(REPO / "examples")) for p in EXAMPLES],
)
def test_example(path: Path, tmp_path: Path) -> None:
    """Check that one example script exits with code 0.

    Parameters
    ----------
    path : Path
        The example script to run.
    tmp_path : Path
        A new working directory for the script.
    """
    result = run_example(path, tmp_path)
    tail = "\n".join(result.stderr.splitlines()[-50:])
    assert result.returncode == 0, tail


def test_run_example_reports_failure(tmp_path: Path) -> None:
    """Check that a failing script gives its exit code back.

    Parameters
    ----------
    tmp_path : Path
        A new directory that holds the failing script.
    """
    bad = tmp_path / "bad.py"
    bad.write_text("raise SystemExit(3)\n", encoding="utf-8")
    assert run_example(bad, tmp_path).returncode == 3
