"""Time SC-002 and SC-003 of spec 009 on the 94-fault model.

Usage::

    python -m benchmarks.native_model.timing --write specs/009-native-model-evaluation/measurements.md

SC-002: 10 000 calls of ``model["group_0"].evaluate_value`` on 3 points (target < 1 s).
SC-003: median of 5 ``model.evaluate_model`` calls on 5000 points (target <= 0.07 s).
Both are also timed with the native model off (the 007 path), for reference.
The build takes about 7 minutes. The section "After spec 009" is added to the file.
"""

# ruff: noqa: ANN001, ANN201, ANN202, D103  (a measurement script)

from __future__ import annotations

import argparse
import cProfile
import io
import os
import pstats
import statistics
import subprocess
import time
from pathlib import Path

from benchmarks.fault_evaluation import many_faults

SC002_LIMIT = 1.0
SC003_LIMIT = 0.07
FEATURE = "group_0"  # the 94-fault model has no feature "strati"


def _sc002(model):
    feature = model[FEATURE]
    p = many_faults.points(3)
    feature.evaluate_value(p)

    def run():
        for _ in range(10000):
            feature.evaluate_value(p)

    t = time.perf_counter()
    run()
    return time.perf_counter() - t, run


def _sc003(model):
    p = many_faults.points(5000)
    model.evaluate_model(p)
    times = []
    for _ in range(5):
        t = time.perf_counter()
        model.evaluate_model(p)
        times.append(time.perf_counter() - t)
    return statistics.median(times)


def _cpu():
    for line in Path("/proc/cpuinfo").read_text().splitlines():
        if line.startswith("model name"):
            return line.split(":", 1)[1].strip()
    return "unknown"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--write", type=Path, required=True)
    args = parser.parse_args(argv)
    load = os.getloadavg()
    model, _ = many_faults.build()
    result = {}
    for name, flag in (("native", True), ("python", False)):
        model._native_model_enabled = flag
        sc2, run = _sc002(model)
        result[name] = (sc2, _sc003(model))
        if name == "native" and sc2 >= SC002_LIMIT:
            prof = cProfile.Profile()
            prof.runcall(run)
            out = io.StringIO()
            pstats.Stats(prof, stream=out).sort_stats("cumulative").print_stats(15)
            result["profile"] = out.getvalue()
    sha = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    sc2, sc3 = result["native"]
    ok2, ok3 = sc2 < SC002_LIMIT, sc3 <= SC003_LIMIT
    lines = [
        "",
        "## After spec 009",
        "",
        f"Commit: `{sha}`",
        f"CPU: {_cpu()}",
        f"RAYON_NUM_THREADS: {os.environ.get('RAYON_NUM_THREADS', 'not set')}",
        f"OMP_NUM_THREADS: {os.environ.get('OMP_NUM_THREADS', 'not set')}",
        f"Load average at start (1, 5, 15 min): {load[0]:.2f}, {load[1]:.2f}, {load[2]:.2f}",
        "",
        "| Target | Native model | 007 path (reference) | Limit | Result |",
        "| --- | --- | --- | --- | --- |",
        (
            f"| SC-002: 10 000 `evaluate_value` calls, 3 points | {sc2:.3f} s | "
            f"{result['python'][0]:.3f} s | < {SC002_LIMIT} s | {'pass' if ok2 else 'FAIL'} |"
        ),
        (
            f"| SC-003: median of 5 `evaluate_model`, 5000 points | {sc3:.4f} s | "
            f"{result['python'][1]:.4f} s | <= {SC003_LIMIT} s | {'pass' if ok3 else 'FAIL'} |"
        ),
        "",
    ]
    if "profile" in result:
        lines += [
            "cProfile, SC-002, top 15 by cumulative time:",
            "",
            "```",
            result["profile"].rstrip(),
            "```",
            "",
        ]
    with args.write.open("a") as f:
        f.write("\n".join(lines))
    print("\n".join(lines))


if __name__ == "__main__":
    main()
