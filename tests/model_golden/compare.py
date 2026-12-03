"""Comparison of two engines and the report."""

from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
import tempfile
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import List, Optional, Sequence

from LoopStructural.modelling.core._recipe_io import (
    read_recipe_file,
    solved_fields_path,
    save_solved_fields,
)

from LoopStructural.modelling.core._recipe_schema import RecipeError

from . import analytic, cases
from .cases import BuildCase, all_cases
from .engines import REFERENCE_ENGINE, NotSupported, get_engine
from .measures import CaseResult, Record, capture, compare_results

_STATUSES = ("pass", "fail", "not_supported", "error")

REPORT_SCHEMA: str = "LoopStructural.ModelGoldenReport"
REPORT_VERSION: int = 1


@dataclass
class Report:
    """Records of one comparison run."""

    engine_a: str
    engine_b: str
    tier: str
    stage: Optional[str]
    commit: str
    created: str
    records: List[Record]

    @property
    def passed(self) -> bool:
        """True if there is no failure."""
        return not self.failures()

    def failures(self) -> List[Record]:
        """Return the failed records."""
        return [
            r
            for r in self.records
            if r.status in ("fail", "error") or (r.status == "not_supported" and r.required)
        ]

    def summary(self) -> str:
        """Return one line for each failure."""
        return "\n".join(
            f"{r.case} {r.measure} {r.feature}: {r.difference} > {r.tolerance} ({r.reason})"
            for r in self.failures()
        )

    def to_dict(self) -> dict:
        """Return the report as a dictionary."""
        records = []
        for r in self.records:
            d = asdict(r)
            for key, value in d.items():
                if isinstance(value, float) and not math.isfinite(value):
                    d[key] = None  # JSON has no nan or inf
            records.append(d)
        return {
            "schema": REPORT_SCHEMA,
            "version": REPORT_VERSION,
            "engine_a": self.engine_a,
            "engine_b": self.engine_b,
            "tier": self.tier,
            "stage": self.stage,
            "commit": self.commit,
            "created": self.created,
            "passed": self.passed,
            "counts": {k: sum(r.status == k for r in self.records) for k in _STATUSES},
            "records": records,
        }

    def write(self, path: Path) -> None:
        """Write the report as JSON."""
        Path(path).write_text(json.dumps(self.to_dict(), indent=2, allow_nan=False), encoding="utf-8")


def _unsupported(exc: BaseException) -> bool:
    """Return True if the exception, or its cause, means "not supported"."""
    kinds = (NotSupported, NotImplementedError, ImportError)
    return isinstance(exc, kinds) or isinstance(exc.__cause__, kinds)


def compare_case(
    case: BuildCase,
    engine_a: str,
    engine_b: str,
    tier: str,
    workdir: Path,
    required: bool = False,
) -> List[Record]:
    """Compare one case with two engines.

    Parameters
    ----------
    case : BuildCase
        The case.
    engine_a, engine_b : str
        Engine names. ``engine_a`` may be ``reference`` in the re-solve tier.
    tier : str
        ``same-field`` or ``re-solve``.
    workdir : Path
        Folder for the copy of the case.
    required : bool, default False
        True if the case is required by a stage.

    Returns
    -------
    list of Record
        One record for each measure, or one ``build`` record on failure.

    Raises
    ------
    ValueError
        If the tier is ``same-field`` and ``engine_a`` is ``reference``.
    """
    if tier == "same-field" and engine_a == REFERENCE_ENGINE:
        raise ValueError("The same-field tier cannot use the reference engine")
    copy = Path(workdir) / case.case_id
    copy.mkdir(parents=True, exist_ok=True)
    for name in ("recipe.yaml", "data.csv"):
        shutil.copy(cases.CASES_DIR / case.case_id / name, copy / name)
    recipe = copy / "recipe.yaml"
    same = tier == "same-field"

    def build_record(status: str, who: str, exc: BaseException) -> List[Record]:
        reason = f"{who}: {exc}"
        return [Record(case.case_id, tier, "build", None, None, None, None, None, status, reason, required)]

    who = engine_a
    try:
        if same:
            who = "python"
            model = get_engine("python").build(recipe, False)
            try:
                save_solved_fields(model, solved_fields_path(recipe), read_recipe_file(recipe))
            except RecipeError as exc:
                return build_record("not_supported", "python", exc)
        who = engine_a
        if engine_a == REFERENCE_ENGINE:
            result_a, model_a = CaseResult.load(case.directory / "reference.npz"), None
        else:
            model_a = get_engine(engine_a).build(recipe, same)
            result_a = capture(model_a)
        who = engine_b
        model_b = get_engine(engine_b).build(recipe, same)
        result_b = capture(model_b, levels=result_a.levels)
        records = compare_results(case.case_id, tier, result_a, result_b, model_a, model_b, required)
        if case.source == "analytic":
            who = "analytic"
            name = case.case_id[len("an_"):]
            errors_b = {c.name: c for c in analytic.check(name, model_b)}
            errors_a = {c.name: c for c in analytic.check(name, model_a)} if model_a is not None else {}
            for key, c in errors_b.items():
                ea = errors_a[key].error if key in errors_a else None
                diff = c.error if ea is None else max(ea, c.error)
                status = "pass" if diff <= c.tolerance else "fail"
                records.append(
                    Record(case.case_id, tier, "analytic", key, ea, c.error, diff, c.tolerance, status, None, required)
                )
        return records
    except Exception as exc:  # the run goes on with the next case
        return build_record("not_supported" if _unsupported(exc) else "error", who, exc)


def compare_engines(
    engine_a: str,
    engine_b: str,
    *,
    tier: str,
    cases: Optional[Sequence[str]] = None,
    stage: Optional[str] = None,
    workdir: Optional[Path] = None,
) -> Report:
    """Compare cases with two engines and return a report.

    Parameters
    ----------
    engine_a, engine_b : str
        Engine names.
    tier : str
        ``same-field`` or ``re-solve``.
    cases : sequence of str, optional
        Case ids. The default is all cases.
    stage : str, optional
        Stage name. Its cases are required.
    workdir : Path, optional
        Work folder. The default is a new temporary folder.

    Returns
    -------
    Report
        The report.

    Raises
    ------
    ValueError
        If a required case id is not a case, or on a bad tier and engine.
    """
    from . import cases as cases_module

    known = all_cases()
    required = set(cases_module.load_stage(stage).cases) if stage else set()
    if required - set(known):
        raise ValueError(f"Required cases are not cases: {sorted(required - set(known))}")
    ids = sorted(known) if cases is None else list(cases)
    if set(ids) - set(known):
        raise ValueError(f"Unknown case ids: {sorted(set(ids) - set(known))}")
    root = Path(workdir) if workdir is not None else Path(tempfile.mkdtemp(prefix="model_golden_"))
    records: List[Record] = []
    for case_id in ids:
        records += compare_case(known[case_id], engine_a, engine_b, tier, root, case_id in required)
    try:
        commit = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=Path(__file__).parent,
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        commit = "unknown"
    created = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    return Report(engine_a, engine_b, tier, stage, commit, created, records)


def main(argv: Optional[List[str]] = None) -> int:
    """Run the command line and return the exit code."""
    parser = argparse.ArgumentParser(prog="python -m tests.model_golden.compare")
    parser.add_argument("--engine-a", default=REFERENCE_ENGINE)
    parser.add_argument("--engine-b", default="python")
    parser.add_argument("--tier", choices=["same-field", "re-solve"], default="re-solve")
    parser.add_argument("--case", action="append", default=None)
    parser.add_argument("--stage", default=None)
    parser.add_argument("--report", default="model_golden_report.json")
    args = parser.parse_args(argv)
    report = compare_engines(
        args.engine_a, args.engine_b, tier=args.tier, cases=args.case, stage=args.stage
    )
    document = report.to_dict()
    if report.summary():
        print(report.summary())
    print(document["counts"])
    report.write(Path(args.report))
    return 0 if report.passed else 1


if __name__ == "__main__":
    sys.exit(main())
