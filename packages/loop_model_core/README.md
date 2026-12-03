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

The version of the model is `NATIVE_MODEL_VERSION = 1`.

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
