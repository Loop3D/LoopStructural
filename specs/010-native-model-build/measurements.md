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
| SC-002 | 94-fault build from zero <= 0.05 x cg median | 3.754 s | 65.535 s | FAIL |
| SC-003 | claudius build <= 1.3 x native median | 0.404 s | 0.273 s | pass |
| SC-004 | update of `regularisation` x 1.1 <= 0.25 x native build from zero | 16.384 s | 9.779 s | pass |

Python part (`prepare_native_job`, total per build, median of 3): 94 faults 0.897 s, claudius 0.006 s.

### Profile SC-002 (cProfile, top 15, separate run)

```
169938714 function calls (167714705 primitive calls) in 94.423 seconds

   Ordered by: cumulative time
   List reduced from 1653 to 15 due to restriction <15>

   ncalls  tottime  percall  cumtime  percall filename:lineno(function)
        1    0.000    0.000   94.800   94.800 /home/lgrose/dev/LoopStructural-010/benchmarks/native_build/timing.py:214(build_94)
        1    0.000    0.000   94.800   94.800 /home/lgrose/dev/LoopStructural-010/benchmarks/fault_evaluation/many_faults.py:186(build)
  762/100    0.001    0.000   94.179    0.942 /home/lgrose/dev/LoopStructural-010/LoopStructural/utils/_api_registry.py:25(wrapper)
        1    0.000    0.000   90.362   90.362 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/core/geological_model.py:1655(update)
        1    0.000    0.000   90.360   90.360 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/core/geological_model.py:1662(_update)
        1    0.000    0.000   90.359   90.359 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/core/geological_model.py:1696(_build_features)
        1    0.000    0.000   90.359   90.359 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/core/_native_build.py:710(build)
        1    0.000    0.000   90.358   90.358 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/core/_native_build.py:685(_walk)
        4    0.001    0.000   51.739   12.935 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/core/_native_build.py:644(flush)
        1   51.725   51.725   51.725   51.725 {method 'build_features' of 'builtins.NativeModel' objects}
      940    0.541    0.001   32.133    0.034 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/features/fault/_fault_segment.py:732(apply_to_points)
    10340    0.088    0.000   30.903    0.003 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/features/fault/_fault_segment.py:367(_evaluate_frame)
1449539/8459    0.821    0.000   29.942    0.004 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/features/builders/_base_builder.py:106(up_to_date)
     6540    0.029    0.000   29.531    0.005 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/features/fault/_fault_segment.py:458(_evaluate_frame_legacy)
        2    0.000    0.000   29.015   14.508 /home/lgrose/dev/LoopStructural-010/LoopStructural/modelling/core/_native_build.py:675(_python_build)
```

## Gate

- Command: `python -m tests.model_golden.compare --engine-a python-build --engine-b native-build --tier re-solve --stage 010`
- Records: 753, pass: 753, fail: 0 (not_supported 0, error 0)
- Summary line: `{'pass': 753, 'fail': 0, 'not_supported': 0, 'error': 0}`
- `pytest -m golden_slow tests/native_build/test_golden_010.py -q`: 1 passed (1033 s)
- Commit: 7e558f69859d56f5d761b501f4b670add6477b5b
- Recipes tightened in this wave (three; solver tol/rtol, per run-state.json decisions; comparison tolerances unchanged): ex_advanced_1_map_with_faults, ex_advanced_3_local_weights_b, ex_fault_1_faulted_intrusion. an_fault_splay was tightened in T018 (wave 7).
