<!-- Written in ASD-STE100 Simplified Technical English. -->

# Measurements: spec 009

## Start

Start condition: met. These files and functions exist on the base branch:

- `packages/loop_model_core/src/fault/mod.rs`
- `LoopStructural/modelling/features/_native_faults.py`: `chain_for`,
  `field_for`, `_grid`, `_fault_spec`, `_region`, `_Build`
- `tests/model_golden/engines.py`: `register_engine`, `recipe_engine`
- `tests/model_golden/compare.py`: `compare_engines`

Merge commits on the base branch (`feat/009-native-model-evaluation`):

| Part | Commit | Note |
| --- | --- | --- |
| Pull request 431 (spec 007, `feat/007-native-fault-kernel`) | `dd4e73da` | Merge commit. |
| Spec 008 (`feat/008-model-golden-suite`) | `3e2c44ca` | Branch tip. It is the base of this branch. |
| Spec 012 (`feat/012-complete-model-recipe`) | `7ccf5365` | Branch tip. It is in the history of spec 008. |

## OP4 check: writes into a node array `c`

Command: `git grep -n "\.c\[" -- packages/loop_interpolation/src LoopStructural`

| Location | Kind | Result |
| --- | --- | --- |
| `_discrete_interpolator.py:318` `self.c[:] = np.nan` | In-place write | Safe. It is right after `self.c = np.zeros(...)` in `_pre_solve`. |
| `_constant_norm.py:70` `self.interpolator.c[...]` | Read | No write. |
| `_discrete_interpolator.py:975` `self.c[idc]` | Read | No write. |
| `_discrete_interpolator.py:1044` `self.c[self.region]` | Read (copied) | No write. |

No other in-place write into `c` was found. The OP4 default holds.

## After spec 009

Commit: `e1ad409da585817b9be9fa12d2d17e5f2a753cfd`
CPU: 12th Gen Intel(R) Core(TM) i7-12700H
RAYON_NUM_THREADS: not set
OMP_NUM_THREADS: not set
Load average at start (1, 5, 15 min): 0.57, 3.56, 7.92

| Target | Native model | 007 path (reference) | Limit | Result |
| --- | --- | --- | --- | --- |
| SC-002: 10 000 `evaluate_value` calls, 3 points | 0.272 s | 143.391 s | < 1.0 s | pass |
| SC-003: median of 5 `evaluate_model`, 5000 points | 0.0151 s | 0.0345 s | <= 0.07 s | pass |
