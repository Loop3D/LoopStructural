# loop-model-core

Native (Rust) model evaluation for LoopStructural.

## Fault kernel

The fault kernel restores points through the faults of a LoopStructural
feature. It also evaluates values and gradients. LoopStructural uses it
automatically. Install it with `pip install loopstructural[native]`.

The kernel version is `FAULT_KERNEL_VERSION = 1`. If the version does not
match, LoopStructural logs one warning and uses the Python path.

The classes are `FaultChain` (`restore`, `frame_value`, `feature_gradient`)
and `GridField` (`values`, `gradients`).

The native path is on by default. The switch is
`LoopStructuralConfig.native_faults`. It wins over the environment variable
`LOOPSTRUCTURAL_NATIVE_FAULTS=0`.

The kernel releases the Python GIL and uses a thread pool. Set
`LoopStructuralConfig.native_threads` to the thread count. `None` or `0`
uses all cores.

For the spec dict, see [specs/007-native-fault-kernel/plan.md](../../specs/007-native-fault-kernel/plan.md) (D2b).

## Native model

The class `NativeModel` evaluates a whole built model. It has these
methods and attributes:

```python
class NativeModel:                               # frozen
    def __init__(self, spec: dict) -> None: ...  # ValueError for a bad spec
    def updated(self, changes: dict) -> "NativeModel": ...
    fault_count: int
    feature_count: int
    def feature_values(self, feature: int, points: np.ndarray, threads: int) -> np.ndarray: ...
    def feature_gradients(self, feature: int, points: np.ndarray, scale: float, threads: int
                          ) -> tuple[np.ndarray, int]: ...
    def model_ids(self, points: np.ndarray, threads: int) -> np.ndarray: ...
    def model_gradients(self, points: np.ndarray, scale: float, threads: int) -> np.ndarray: ...
```

The version of the model is `NATIVE_MODEL_VERSION = 2`. The spec dict has its own `"version": 1`.

A `NativeModel` is read only. Its spec dict has these keys:

```json
{
  "version": 1,
  "block": {"side_epsilon": 1e-9, "extension": "smooth", "exact": 1.0, "limit": 2.0, "step": 0.1},
  "bounds": {"origin": [0, 0, 0], "maximum": [1000, 1000, 500]},
  "faults": [ "<fault dict, as in the fault kernel>" ],
  "features": [
    {"name": "strati", "field": "<grid dict, as in the fault kernel>", "faults": [3, 0, 1], "regions": ["<region dict>"]},
    null
  ],
  "groups": [ {"feature": 0, "units": [[0.0, 100.0, 1], [100.0, 200.0, 2]]}, {"feature": null, "units": []} ]
}
```

The method `updated` returns a new snapshot. It does not change the
original. The new snapshot shares the parts that did not change. The
argument is a dict with these optional keys: `faults`, `features`,
`groups` and `bounds`. A fault index in the new dicts must be below the
new `fault_count`. Otherwise `updated` raises `ValueError`.

LoopStructural makes a `NativeModel` from the built Python model. The
switch is `LoopStructuralConfig.native_model` or the environment
variable `LOOPSTRUCTURAL_NATIVE_MODEL`.

## Native build

The method `build_features` solves the interpolation of many features in
one call. It does not call Python for each feature. The crate depends on
the Rust library `loop-interpolation-core` and calls its solver directly.

```python
class NativeModel:
    def build_features(self, jobs: list[dict], faults: list[dict], threads: int
                       ) -> tuple["NativeModel", list[dict]]: ...
    def restore(self, order: list[int], points: np.ndarray, reverse: bool,
                sides: list[int], restored: list[bool], threads: int) -> np.ndarray: ...
    def feature_values(self, feature, points, threads, sides=None, restored=None): ...
    def feature_gradients(self, feature, points, scale, threads, sides=None, restored=None): ...
```

`build_features` returns a new snapshot and one report dict for each job.
The original snapshot does not change. It releases the GIL. A bad job
raises `ValueError`. A failed solve raises `RuntimeError`. Both messages
have the job name.

A job dict has these keys:

```json
{
  "target": {"feature": 3},
  "name": "strati",
  "grid": {"origin": [0,0,0], "nsteps": [41,41,21], "step_vector": [25,25,25],
           "local_origin": null, "local_rotation": null},
  "faults": [0, 2],
  "vector_faults": [2, 0],
  "data": {"value": "<float64 (n, 5)>", "gradient": "<float64 (n, 7)>", "...": "..."},
  "inputs": "<row indices, core weights and settings>",
  "orthogonal": [],
  "equality": [],
  "warm_start": true,
  "feature": {"faults": [0, 2], "regions": []}
}
```

`target` is `{"feature": i}` or `{"fault": k, "coordinate": c}`. A report
dict has `target`, `name`, `converged`, `iterations`, `residual`,
`warm_start`, `seconds`, `warnings`, `excluded`, `data` and `values`.

`restore` moves points through the faults of `order`. `sides` uses the
codes `2` (free), `0` (absent), `1` (hanging) and `-1` (foot). `None`
means free and not restored.

LoopStructural uses `build_features` automatically when the native model
is on. Python sets up each feature. A feature that the native build does
not support uses the Python build. LoopStructural logs one warning for
each feature and setting.
