# Measurements of spec 010

## Start

- `loop_model_core.NativeModel`: found
- `LoopStructural.modelling.core._native_model`: found
- `LoopStructural.modelling.core._change_tracking.mark_stale`: found
- `tests.model_golden.engines.register_engine`: found
- `benchmarks.fault_evaluation.many_faults.build`: found

Commit: `49dc0e26f367b79a1d6b090e2fe04d19f77112bd`
CPU: 12th Gen Intel(R) Core(TM) i7-12700H
RAYON_NUM_THREADS: not set
OMP_NUM_THREADS: not set
Native build off (`_native_build_enabled = False`): attribute not present yet

## Baselines

Median of 3 builds, no profiler. The claudius model is the data of `load_claudius`, the bounding box of the data and one FDI foliation `strati` (`nelements=1e4`, as `examples/1_basic/plot_2_surface_modelling.py`); `examples/claudius_fdi_comparison.py` does not exist. The solver is set on every feature build.

| Model | Solver | Median build time |
| --- | --- | --- |
| 94 faults | cg | 516.655 s |
| 94 faults | native | 1668.455 s |
| claudius | cg | 75.232 s |
| claudius | native | 19.870 s |

## Targets

- SC-002 (94 faults): 0.05 x cg median = 25.833 s
- SC-003 (claudius): 1.3 x native median = 25.831 s
