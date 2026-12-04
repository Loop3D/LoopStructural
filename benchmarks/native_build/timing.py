"""Time the model build of spec 010 (FR-010): baselines and targets.

Usage::

    python -m benchmarks.native_build.timing --baseline --write specs/010-native-model-build/measurements.md

``--baseline`` times the build of the 94-fault model (``many_faults.build``) and of the
claudius model with the solvers ``cg`` and ``native``, the native build off.
Each time is the median of 3 runs. The 94-fault build takes about 7 minutes with ``cg``.
SC-002 target: 0.05 x the ``cg`` median (94 faults). SC-003 target: 1.3 x the ``native``
median (claudius). The sections "Start", "Baselines" and "Targets" are written to the file.

``--measure`` times the same builds with the native build on (the default) and writes the
section "Results" to the file: SC-002, SC-003 and SC-004 (94 faults built, then
``regularisation`` x 1.1 on ``group_0`` and ``update()``; target 0.25 x the native build
from zero), each with its target and pass or fail, and the time of ``prepare_native_job``.
If a target fails, a ``cProfile`` run (top 15) of that build is written too.
"""

# ruff: noqa: ANN001, ANN002, ANN003, ANN201, ANN202, D103  (a measurement script)

from __future__ import annotations

import argparse
import cProfile
import importlib
import io
import os
import pstats
import re
import statistics
import subprocess
import time
from pathlib import Path

from benchmarks.fault_evaluation import many_faults
from LoopStructural import GeologicalModel
from LoopStructural.datasets import load_claudius
from LoopStructural.modelling.core._native_build import native_build_enabled
from LoopStructural.modelling.features.builders import _geological_feature_builder as _gfb

RUNS = 3
SC002_FACTOR = 0.05
SC003_FACTOR = 1.3
SC004_FACTOR = 0.25
START_CHECKS = (
    ("loop_model_core", "NativeModel"),
    ("LoopStructural.modelling.core._native_model", None),
    ("LoopStructural.modelling.core._change_tracking", "mark_stale"),
    ("tests.model_golden.engines", "register_engine"),
    ("benchmarks.fault_evaluation.many_faults", "build"),
)


def _start_check():
    """Return the rows of the start check as (name, found)."""
    rows = []
    for module, name in START_CHECKS:
        try:
            found = name is None or hasattr(importlib.import_module(module), name)
        except ImportError:
            found = False
        rows.append((f"{module}.{name}" if name else module, found))
    return rows


def _native_build_off():
    """Set ``_native_build_enabled = False`` on new models when the model has the attribute."""
    probe = GeologicalModel([0, 0, 0], [1, 1, 1])
    if not hasattr(probe, "_native_build_enabled"):
        return False
    original = GeologicalModel.__init__

    def init(self, *args, **kwargs):
        original(self, *args, **kwargs)
        self._native_build_enabled = False

    GeologicalModel.__init__ = init
    return True


def _force_solver(solver):
    """Make every feature build use ``solver``; return the function that undoes it."""
    original = _gfb.GeologicalFeatureBuilder.build

    def build(self, *args, **kwargs):
        return original(self, *args, **{**kwargs, "solver": solver})

    _gfb.GeologicalFeatureBuilder.build = build
    return lambda: setattr(_gfb.GeologicalFeatureBuilder, "build", original)


def build_94_faults():
    many_faults.build()


def build_claudius():
    """Build the claudius model: one FDI foliation on the bounding box of the data."""
    data, bb = load_claudius()
    model = GeologicalModel(bb[0, :], bb[1, :])
    model.data = data
    model.create_and_add_foliation("strati", interpolatortype="FDI", nelements=int(1e4))
    model.update()


def _median(build, solver):
    undo = _force_solver(solver)
    try:
        times = []
        for _ in range(RUNS):
            start = time.perf_counter()
            build()
            times.append(time.perf_counter() - start)
        return statistics.median(times)
    finally:
        undo()


def _cpu():
    for line in Path("/proc/cpuinfo").read_text().splitlines():
        if line.startswith("model name"):
            return line.split(":", 1)[1].strip()
    return "unknown"


def baseline(path):
    rows = _start_check()
    lines = ["# Measurements of spec 010", "", "## Start", ""]
    lines += [f"- `{name}`: {'found' if found else 'MISSING'}" for name, found in rows]
    if not all(found for _, found in rows):
        path.write_text("\n".join(lines) + "\n")
        raise SystemExit("start check failed: " + path.as_posix())
    off = _native_build_off()
    sha = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    lines += [
        "",
        f"Commit: `{sha}`",
        f"CPU: {_cpu()}",
        f"RAYON_NUM_THREADS: {os.environ.get('RAYON_NUM_THREADS', 'not set')}",
        f"OMP_NUM_THREADS: {os.environ.get('OMP_NUM_THREADS', 'not set')}",
        f"Native build off (`_native_build_enabled = False`): {'yes' if off else 'attribute not present yet'}",
        "",
    ]
    t = {
        (model, solver): _median(build, solver)
        for model, build in (("94 faults", build_94_faults), ("claudius", build_claudius))
        for solver in ("cg", "native")
    }
    lines += [
        "## Baselines",
        "",
        (f"Median of {RUNS} builds, no profiler. The claudius model is the data of `load_claudius`, "
        "the bounding box of the data and one FDI foliation `strati` (`nelements=1e4`, "
        "as `examples/1_basic/plot_2_surface_modelling.py`); `examples/claudius_fdi_comparison.py` "
        "does not exist. The solver is set on every feature build."),
        "",
        "| Model | Solver | Median build time |",
        "| --- | --- | --- |",
    ]
    lines += [f"| {m} | {s} | {v:.3f} s |" for (m, s), v in t.items()]
    lines += [
        "",
        "## Targets",
        "",
        f"- SC-002 (94 faults): {SC002_FACTOR} x cg median = {SC002_FACTOR * t['94 faults', 'cg']:.3f} s",
        f"- SC-003 (claudius): {SC003_FACTOR} x native median = {SC003_FACTOR * t['claudius', 'native']:.3f} s",
        "",
    ]
    path.write_text("\n".join(lines))
    print("\n".join(lines))


def _times(build):
    """Time ``build`` ``RUNS`` times; return the times and the times of ``prepare_native_job``."""
    prepare = []
    original = _gfb.GeologicalFeatureBuilder.prepare_native_job
    spent = [0.0]

    def timed(self, *args, **kwargs):
        start = time.perf_counter()
        try:
            return original(self, *args, **kwargs)
        finally:
            spent[0] += time.perf_counter() - start

    _gfb.GeologicalFeatureBuilder.prepare_native_job = timed
    try:
        times = []
        for _ in range(RUNS):
            spent[0] = 0.0
            start = time.perf_counter()
            build()
            times.append(time.perf_counter() - start)
            prepare.append(spent[0])
        return times, prepare
    finally:
        _gfb.GeologicalFeatureBuilder.prepare_native_job = original


def _profile(build):
    """Return the top 15 functions (cumulative time) of one ``build``."""
    profile = cProfile.Profile()
    profile.runcall(build)
    out = io.StringIO()
    pstats.Stats(profile, stream=out).sort_stats("cumulative").print_stats(15)
    return out.getvalue()


def measure(path):
    text = path.read_text()
    target = {k: float(re.search(rf"{k} .*= ([\d.]+) s", text).group(1)) for k in ("SC-002", "SC-003")}
    models = []

    def build_94():
        model, _ = many_faults.build()
        assert native_build_enabled(model)  # the native build is on, not the Python build
        models[:] = [model]

    t94, p94 = _times(build_94)
    t94 = statistics.median(t94)
    target["SC-004"] = SC004_FACTOR * t94
    update = []
    builder = models[0]["group_0"].builder
    for _ in range(RUNS):
        r = builder.build_arguments["regularisation"]
        start = time.perf_counter()
        builder.update_build_arguments({"regularisation": r * 1.1})
        models[0].update()
        update.append(time.perf_counter() - start)
    tcl, pcl = _times(build_claudius)
    got = {
        "SC-002": t94,
        "SC-003": statistics.median(tcl),
        "SC-004": statistics.median(update),
    }
    what = {
        "SC-002": "94-fault build from zero <= 0.05 x cg median",
        "SC-003": "claudius build <= 1.3 x native median",
        "SC-004": "update of `regularisation` x 1.1 <= 0.25 x native build from zero",
    }
    lines = [
        "## Results",
        "",
        f"Native build on (default), median of {RUNS}, no profiler, same computer and threads as Baselines.",
        "",
        "| SC | Measure | Target | Measured | Result |",
        "| --- | --- | --- | --- | --- |",
    ]
    lines += [
        f"| {k} | {what[k]} | {target[k]:.3f} s | {got[k]:.3f} s | {'pass' if got[k] <= target[k] else 'FAIL'} |"
        for k in got
    ]
    lines += [
        "",
        (
            f"Python part (`prepare_native_job`, total per build, median of {RUNS}): "
            f"94 faults {statistics.median(p94):.3f} s, claudius {statistics.median(pcl):.3f} s."
        ),
        "",
    ]
    for k, build in (("SC-002", build_94), ("SC-003", build_claudius)):
        if got[k] > target[k]:
            lines += [f"### Profile {k} (cProfile, top 15, separate run)", "", "```", _profile(build).strip(), "```", ""]
    if got["SC-004"] > target["SC-004"]:
        lines += ["SC-004 failed: the update is one `group_0` solve; see the profile of SC-002 for the build.", ""]
    block = "\n".join(lines)
    text = re.sub(r"## Results\n.*?(?=\n## |\Z)", "", text, flags=re.DOTALL).rstrip() + "\n"
    head, sep, tail = text.partition("\n## Gate")
    path.write_text(head.rstrip() + "\n\n" + block + ("\n## Gate" + tail if sep else ""))
    print(block)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--baseline", action="store_true")
    parser.add_argument("--measure", action="store_true")
    parser.add_argument("--write", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.measure:
        measure(args.write)
    if args.baseline:
        baseline(args.write)


if __name__ == "__main__":
    main()
