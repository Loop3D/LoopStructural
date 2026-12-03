"""Explicit command that writes the reference files (FR-009, FR-012)."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
from pathlib import Path
from typing import List, Optional

import numpy as np
import scipy

import LoopStructural
from LoopStructural.modelling.core._recipe_io import (
    read_recipe_file,
    recipe_digest,
    write_recipe_file,
)
from LoopStructural.modelling.core._recipe_schema import validate_recipe

from . import analytic
from .cases import BuildCase, all_cases, case_tags, get_case
from .engines import get_engine
from .measures import capture

_ROOT = Path(__file__).resolve().parents[2]
_FILES = ("recipe.yaml", "data.csv", "reference.npz", "reference.json")
_THREAD_VARIABLES = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "RAYON_NUM_THREADS",
)


def _sha256(path: Path) -> str:
    """Return the SHA-256 digest of a file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _git(*args: str) -> Optional[str]:
    """Return the output of a git command, or None if it fails."""
    try:
        return subprocess.check_output(["git", *args], cwd=_ROOT, text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def _cpu_model() -> str:
    """Return the CPU model name."""
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor()


def provenance() -> dict:
    """Return the provenance of the run.

    The host name is not part of the result (OP8).

    Returns
    -------
    dict
        Commit, dirty flag, computer, operating system, thread settings and
        package versions.
    """
    threads = {"cpu_count": os.cpu_count()}
    threads.update({k: os.environ.get(k) for k in _THREAD_VARIABLES})
    return {
        "commit": _git("rev-parse", "HEAD") or "unknown",
        "dirty": bool(_git("status", "--porcelain")),
        "computer": {"cpu": _cpu_model(), "machine": platform.machine()},
        "os": platform.platform(),
        "threads": threads,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "LoopStructural": LoopStructural.__version__,
    }


def _source_model(case: BuildCase):
    """Return the model that the case function makes."""
    if case.source == "analytic":
        return analytic.make_model(case.function)
    from tests.integration import recipe_examples

    return getattr(recipe_examples, case.function)()


def write_case(case: BuildCase, reason: str) -> None:
    """Write the reference files of a case.

    Parameters
    ----------
    case : BuildCase
        The case.
    reason : str
        Why the reference is written. It is stored in ``reference.json``.
    """
    directory = case.directory
    directory.mkdir(parents=True, exist_ok=True)
    model = _source_model(case)
    data_path = directory / "data.csv"
    model.data.to_csv(data_path, index=False)
    write_recipe_file(model.to_recipe_dict(data_reference="data.csv"), case.recipe_path)
    # The reference is the build of the stored recipe, not of the script.
    built = get_engine("python").build(case.recipe_path, False)
    result = capture(built)
    npz_path = directory / "reference.npz"
    result.save(npz_path)
    info = {
        "schema": "LoopStructural.ModelGoldenReference",
        "version": 1,
        "case": case.case_id,
        "source": case.source,
        "reason": reason,
        "engine": "python",
        "recipe_sha256": recipe_digest(read_recipe_file(case.recipe_path)),
        "data_sha256": _sha256(data_path),
        "reference_sha256": _sha256(npz_path),
        "box_size": float(result.box_size),
        "tags": sorted(case_tags(case)),
        "provenance": provenance(),
    }
    (directory / "reference.json").write_text(json.dumps(info, indent=2, sort_keys=True) + "\n")


def validate_case(case: BuildCase) -> List[str]:
    """Return the problems of a case. An empty list means valid."""
    directory = case.directory
    missing = [n for n in _FILES if not (directory / n).is_file()]
    if missing:
        return [f"{case.case_id}: missing file {n}" for n in missing]
    problems: List[str] = []
    try:
        recipe = read_recipe_file(case.recipe_path)
        validate_recipe(recipe)
        info = json.loads((directory / "reference.json").read_text())
        checks = {
            "recipe_sha256": recipe_digest(recipe),
            "data_sha256": _sha256(directory / "data.csv"),
            "reference_sha256": _sha256(directory / "reference.npz"),
            "tags": sorted(case_tags(case)),
        }
        for key, value in checks.items():
            if info.get(key) != value:
                problems.append(f"{case.case_id}: {key} does not match the files")
    except Exception as exc:  # noqa: BLE001  # any read or schema error is a problem
        problems.append(f"{case.case_id}: {type(exc).__name__}: {exc}")
    return problems


def main(argv: Optional[List[str]] = None) -> int:
    """Run the command line and return the exit code."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write the reference files")
    parser.add_argument("--reason", default="", help="why the references change")
    parser.add_argument("--case", nargs="+", metavar="ID", help="case ids (default: all)")
    args = parser.parse_args(argv)
    if args.write and not args.reason.strip():
        parser.error("--write needs a non-empty --reason")
    selected = [get_case(i) for i in args.case] if args.case else list(all_cases().values())
    if args.write:
        for case in selected:
            write_case(case, args.reason.strip())
            print(f"written {case.case_id}")
        return 0
    problems = [p for case in selected for p in validate_case(case)]
    print("\n".join(problems) if problems else f"{len(selected)} cases valid")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
