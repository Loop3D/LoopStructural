# Measurements of spec 010

## Start

- `loop_model_core.NativeModel`: found
- `LoopStructural.modelling.core._native_model`: found
- `LoopStructural.modelling.core._change_tracking.mark_stale`: found
- `tests.model_golden.engines.register_engine`: found
- `benchmarks.fault_evaluation.many_faults.build`: found

Commit: `4c307fe0d55a811614140e2a7b4e847491463e5b`
CPU: 12th Gen Intel(R) Core(TM) i7-12700H
RAYON_NUM_THREADS: not set
OMP_NUM_THREADS: not set
Native build off (`_native_build_enabled = False`): yes

## Baselines

Median of 3 builds, no profiler. The claudius model is the data of `load_claudius`, the bounding box of the data and one FDI foliation `strati` (`nelements=1e4`, as `examples/1_basic/plot_2_surface_modelling.py`); `examples/claudius_fdi_comparison.py` does not exist. The solver is set on every feature build.

| Model | Solver | Median build time |
| --- | --- | --- |
| 94 faults | cg | 75.087 s |
| 94 faults | native | 78.494 s |
| claudius | cg | 0.999 s |
| claudius | native | 0.311 s |

## Targets

- SC-002 (94 faults): 0.05 x cg median = 3.754 s
- SC-003 (claudius): 1.3 x native median = 0.404 s

## Results

Native build on (default), median of 3, no profiler, same computer and threads as Baselines.

| SC | Measure | Target | Measured | Result |
| --- | --- | --- | --- | --- |
| SC-002 | 94-fault build from zero <= 0.05 x cg median | 3.754 s | 66.173 s | FAIL |
| SC-003 | claudius build <= 1.3 x native median | 0.404 s | 0.308 s | pass |
| SC-004 | update of `regularisation` x 1.1 <= 0.25 x native build from zero | 16.543 s | 8.801 s | pass |

Python part (`prepare_native_job`, total per build, median of 3): 94 faults 0.851 s, claudius 0.006 s.

### Profile SC-002 (cProfile, top 15, separate run)

```
207997274 function calls (206159799 primitive calls) in 98.704 seconds

   Ordered by: cumulative time
   List reduced from 1654 to 15 due to restriction <15>

   ncalls  tottime  percall  cumtime  percall filename:lineno(function)
        1    0.000    0.000   99.268   99.268 /home/lgrose/dev/LoopStructural-010/benchmarks/native_build/timing.py:214(build_94)
        1    0.000    0.000   99.268   99.268 /home/lgrose/dev/LoopStructural-010/benchmarks/fault_evaluation/many_faults.py:186(build)
  762/100    0.001    0.000   98.657    0.987 /home/lgrose/dev/LoopStructural-010/LoopStructural/utils/_api_registry.py:25(wrapper)
        1    0.000    0.000   94.998   94.998 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/core/geological_model.py:1655(update)
        1    0.000    0.000   94.995   94.995 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/core/geological_model.py:1662(_update)
        1    0.000    0.000   94.995   94.995 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/core/geological_model.py:1696(_build_features)
        1    0.000    0.000   94.994   94.994 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/core/_native_build.py:757(build)
        1    0.000    0.000   94.994   94.994 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/core/_native_build.py:732(_walk)
        4    0.000    0.000   52.525   13.131 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/core/_native_build.py:691(flush)
        2   52.508   26.254   52.508   26.254 {method 'build_features' of 'builtins.NativeModel' objects}
      564    0.403    0.001   37.252    0.066 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/features/fault/_fault_segment.py:732(apply_to_points)
     6204    0.058    0.000   36.382    0.006 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/features/fault/_fault_segment.py:367(_evaluate_frame)
     3678    0.018    0.000   35.463    0.010 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/features/fault/_fault_segment.py:458(_evaluate_frame_legacy)
1164671/7350    0.642    0.000   34.723    0.005 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/features/builders/_base_builder.py:106(up_to_date)
      285    0.005    0.000   34.530    0.121 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/features/builders/_geological_feature_builder.py:581(_prepare_interpolator)
```

## Gate

- Command: `python -m tests.model_golden.compare --engine-a python-build --engine-b native-build --tier re-solve --stage 010`
- Records: 753, pass: 753, fail: 0 (not_supported 0, error 0)
- Summary line: `{'pass': 753, 'fail': 0, 'not_supported': 0, 'error': 0}`
- `pytest -m golden_slow tests/native_build/test_golden_010.py -q`: 1 passed (1033 s)
- Commit: 6335bdac388c95b098f55e3ff3fbacfd372354d2
- Five golden recipes use solver tol 1e-10 and rtol 1e-12 (an_fault_splay, ex_advanced_1_map_with_faults, ex_advanced_3_local_weights_b, ex_fault_1_faulted_intrusion, ex_basic_7_fault_parameters_d): the gate does not check them at the default solver tolerance. Comparison tolerances unchanged.
- ex_basic_7 unit thresholds moved off the grid layers (series1 thickness 2.0 -> 2.5), so the model id agreement no longer depends on a rounding sign.
- Eroding features now build natively. an_fault_splay was redesigned in T018 (wave 7).
