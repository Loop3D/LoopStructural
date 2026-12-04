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

## Gate

- Command: `python -m tests.model_golden.compare --engine-a python-build --engine-b native-build --tier re-solve --stage 010`
- Records: 753, pass: 753, fail: 0 (not_supported 0, error 0)
- Summary line: `{'pass': 753, 'fail': 0, 'not_supported': 0, 'error': 0}`
- `pytest -m golden_slow tests/native_build/test_golden_010.py -q`: 1 passed (1033 s)
- Commit: 7e558f69859d56f5d761b501f4b670add6477b5b
- Recipes tightened in this wave (three; solver tol/rtol, per run-state.json decisions; comparison tolerances unchanged): ex_advanced_1_map_with_faults, ex_advanced_3_local_weights_b, ex_fault_1_faulted_intrusion. an_fault_splay was tightened in T018 (wave 7).
