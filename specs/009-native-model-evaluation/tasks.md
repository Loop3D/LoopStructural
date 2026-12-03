# Tasks: Native model core, stage 1: evaluate a built model

**Input**: `specs/009-native-model-evaluation/` (`spec.md`, `plan.md`)
**Prerequisites**: `plan.md` (required), `spec.md` (required for the user stories), pull request 431 (spec 007) merged, specs 012 and 008 merged

<!-- Written in ASD-STE100 Simplified Technical English. -->

## Orchestrator notes

- Run this file with the spec-orchestrator skill. It has the rules for the
  worktree, the sub agents, the checks and the commits.
- Waves: 8. Tiers: [S] = simple model, [M] = standard model.
- Do not start a task with "Blocked by".
- Start condition: pull request 431 (package `loop-model-core`,
  `_native_faults.py`) and specs 012 and 008 (`tests/model_golden/`) are
  merged into the base branch. T001 checks this and stops if not.
- Constitution rules for every task: numpy-style docstrings and type hints
  in new Python code; lint target py39 (`from __future__ import
  annotations`; `typing.Optional`, `Dict`, `Tuple` at run time); the public
  `GeologicalModel` API and the public attributes of features do not change
  (FR-005); merge gate `pytest` and `ruff check LoopStructural packages`.
  Rust: doc comments on public items, `cargo fmt --check` and
  `cargo clippy --all-targets --features python -- -D warnings` pass (as
  `.github/workflows/native.yml`).
- Rust commands run with `--manifest-path packages/loop_model_core/Cargo.toml`.
  Python tests that need the native class first run
  `maturin develop --release -m packages/loop_model_core/Cargo.toml` in the
  virtual environment.
- The open points OP1 to OP10 of `plan.md` have defaults. The tasks use the
  defaults. No task is blocked. If a same-field comparison fails, do not
  change a tolerance of spec 008: stop and report.

## Phase 1: Setup

- [x] T001 [Setup] [M] Check the start condition and the node-array writes (Start condition, OP4).
  - Files: `specs/009-native-model-evaluation/measurements.md`
  - Needs: none
  - Wave: 1
  - Done when: `measurements.md` has a section "Start" that records the merge commits of pull request 431, spec 012 and spec 008 on the base branch, and the result of the OP4 check; or the task stops and reports what is missing.
  - Context: Check that these exist: `packages/loop_model_core/src/fault/mod.rs`,
    `LoopStructural/modelling/features/_native_faults.py` (functions
    `chain_for`, `field_for`, `_grid`, `_fault_spec`, `_region`, `_Build`),
    `tests/model_golden/engines.py` (`register_engine`, `recipe_engine`),
    `tests/model_golden/compare.py` (`compare_engines`). If one is missing,
    write nothing and stop. OP4 check: run
    `git grep -n "\.c\[" -- packages/loop_interpolation/src LoopStructural`
    and record each in-place write into a node array `c`. An in-place write
    right after `self.c = <new array>` in the same function is safe. Any
    other write: stop and report (OP4 default is then wrong). Change no code.

- [x] T002 [P] [Found] [S] Add the revision counter of `loop-common` with its test (OP8).
  - Files: `packages/loop_common/src/loop_common/_revision_counter.py`, `packages/loop_common/tests/test_revision_counter.py`
  - Needs: none
  - Wave: 1
  - Done when: `pytest packages/loop_common/tests/test_revision_counter.py -q` passes.
  - Context: Module content:
    `_counter = itertools.count(1)`; `_epoch: int = 0`;
    `def bump_revision() -> int`: `global _epoch; value = next(_counter);
    _epoch = value; return value`; `def current_epoch() -> int`: return
    `_epoch`. Numpy docstrings: "Return a new revision number, larger than
    all earlier numbers, and make it the epoch" and "Return the last
    revision number that was given; 0 if none". Tests: two calls give
    increasing numbers; `current_epoch()` equals the last result; 4 threads
    x 1000 calls give 4000 different numbers.

- [x] T003 [P] [Found] [M] Rust: share faults with `Arc` and add the native model types with stub functions (D1, D2).
  - Files: `packages/loop_model_core/src/lib.rs`, `packages/loop_model_core/src/model/mod.rs`, `packages/loop_model_core/src/model/eval.rs`, `packages/loop_model_core/src/fault/mod.rs`, `packages/loop_model_core/src/python.rs`, `packages/loop_model_core/tests/fault_restore.rs`, `packages/loop_model_core/tests/fault_gradient.rs`
  - Needs: none
  - Wave: 1
  - Done when: `cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel` passes (the 007 tests) and `cargo clippy --manifest-path packages/loop_model_core/Cargo.toml --all-targets --features python -- -D warnings` passes.
  - Context: `FaultChain.faults` becomes `Vec<std::sync::Arc<Fault>>`.
    Change only the places that make a chain: `parse_chain` in `python.rs`
    (`Arc::new` on each parsed fault) and the `chain()` helpers of the two
    test files. `lib.rs` adds `pub mod model;`. `model/mod.rs`: `pub mod
    eval;`, the structs `Model`, `Feature`, `Group`, `Unit`, `Bounds` and
    `PAR_MIN_POINTS = 512` exactly as `plan.md` D1 (with the doc comments).
    `model/eval.rs`: the 5 methods of D2 with their exact signatures; each
    body is `Err("not implemented".into())` (or NaN for
    `feature_value`). No other behaviour change.

- [x] T004 [P] [Setup] [S] Add the test package `tests/native_model` with its fixtures.
  - Files: `tests/native_model/__init__.py`, `tests/native_model/conftest.py`
  - Needs: none
  - Wave: 1
  - Done when: `pytest tests/native_model -q` collects with no error.
  - Context: `__init__.py` is empty. `conftest.py` fixtures:
    `native_on`: `pytest.importorskip("loop_model_core")`; skip if
    `not hasattr(loop_model_core, "NativeModel")`; set
    `LoopStructuralConfig.native_model = True` and restore the old value
    after the test (`from LoopStructural import LoopStructuralConfig`; if the
    attribute does not exist yet, `setattr` it and remove it after).
    `native_off`: the same with `False`, no skip. `analytic_model`: a
    factory fixture `def make(name: str, solver: str | None = None) ->
    GeologicalModel` that calls `tests.model_golden.analytic.make_model(name)`;
    if `solver` is given, it calls
    `f.builder.update_build_arguments({"solver": solver})` for each feature
    with a builder; then `model.update()`, and returns the model.

## Phase 2: Foundation (native evaluation and revisions)

- [x] T005 [P] [Found] [M] Rust test: native model evaluation (D2, D11).
  - Files: `packages/loop_model_core/tests/model_eval.rs`
  - Needs: T003
  - Wave: 2
  - Done when: `cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel --test model_eval` fails with the stubs of T003, then passes after T007.
  - Context: Make grids with a helper as in `tests/fault_restore.rs`
    (`GridField` with a linear field). Tests: (1) no fault: values equal
    `GridField::value`; (2) one fault (copy a fault of `fault_restore.rs`):
    values equal `chain.restore(&order, p, false, &sides, &restored)` then
    `field.value`, with `sides` all `Side::Free` and `restored` all false;
    (3) a feature with a `Region::Unconformity` (`value` 0.5, `sign` true):
    NaN where the field of the region is above 0.5; (4) `model_ids` with two
    groups that overlap: the later group wins; NaN gives -1; (5)
    `feature_gradients` of an unfaulted linear field equals its gradient;
    (6) 2000 points with `threads` 0 and 1 give equal results; (7) an
    index out of range or a `None` feature gives `Err`.

- [x] T006 [P] [Found] [M] Test: revision bump points (D4, FR-006).
  - Files: `tests/native_model/test_revisions.py`
  - Needs: T002, T004
  - Wave: 2
  - Done when: `pytest tests/native_model/test_revisions.py -q` fails before T008 and T009, then passes after T009.
  - Context: `from loop_common._revision_counter import current_epoch`.
    For each change, read `current_epoch()` before and assert a larger value
    after, and a larger `obj._revision`: `fault.displacement = 2.0`,
    `fault.steps = 3`, `fault.faultfunction = "BaseFault3D"`,
    `feature.regions.append(r)`, `feature.regions = []`,
    `feature.faults_enabled = False`, `unconformity.value = 1.0`,
    `builder._up_to_date = False`, `interpolator.up_to_date = False`,
    `interpolator.c = np.zeros(n)`, `bounding_box.origin = ...`,
    `bounding_box.nelements = ...`, `CubicFunction().add_cstr(0, 0)`.
    Assert `type(feature.regions)` is a subclass of `list`. Assert that
    `builder._up_to_date = True` when it is already `True` does not bump.
    Use `analytic_model("fault_throw")` (`conftest.py`). Class default:
    `GeologicalFeature._revision == 0`.

- [x] T007 [Found] [M] Rust: implement native model evaluation (D2).
  - Files: `packages/loop_model_core/src/model/eval.rs`
  - Needs: T005
  - Wave: 3
  - Done when: `cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel` and the same without `--features parallel` pass.
  - Context: Rules of `plan.md` D2: mask with
    `Region::contains(&self.chain, p, sides, restored)` on the unrestored
    point (all regions must contain it), then
    `self.chain.restore(&f.order, p, false, sides, restored)`, then
    `f.field.value(q)`; NaN outside the mask. Gradient: empty `order` gives
    `f.field.gradient(p)`; else `crate::fault::gradient::feature_gradient_threads`
    with `jumping[i] = f.order.contains(&i)`; rows outside the mask are NaN.
    `model_ids`: start -1, groups in order, `u.min < v < u.max`, later
    overwrites, a group with `feature: None` is skipped. `model_gradients`:
    start 0.0, copy rows with no NaN. Batches: with feature `parallel` and
    `points.len() >= PAR_MIN_POINTS` use
    `crate::fault::pool::pool(threads).install(|| par_iter)`; else serial.
    Make `sides` and `restored` once for each batch.

- [x] T008 [Found] [M] Bump revisions in the bounding box and the discrete interpolator (D4).
  - Files: `packages/loop_common/src/loop_common/geometry/_bounding_box.py`, `packages/loop_interpolation/src/loop_interpolation/_discrete_interpolator.py`
  - Needs: T006
  - Wave: 3
  - Done when: `pytest tests/native_model/test_revisions.py -q -k "bounding_box or interpolator"` passes, and `pytest packages/loop_common/tests packages/loop_interpolation/tests -q` passes.
  - Context: `from loop_common._revision_counter import bump_revision`.
    Class attribute `_revision: int = 0` on `BoundingBox` and
    `DiscreteInterpolator`. `BoundingBox`: set `self._revision =
    bump_revision()` at the end of the setters `origin`, `maximum`,
    `nelements` and of `set_local_transform`. `DiscreteInterpolator`: in the
    existing `up_to_date` setter, bump when `value` is false; make `c` a
    property with storage `self._c` (getter returns `self._c`; setter stores
    the value and bumps). All present `self.c = ...` lines then go through
    the setter; keep them. Name the test filter words in the test names of
    T006 if they differ.

- [x] T009 [Found] [M] Bump revisions in features, faults, profiles and builders (D4).
  - Files: `LoopStructural/modelling/core/_change_tracking.py`, `LoopStructural/modelling/features/_base_geological_feature.py`, `LoopStructural/modelling/features/fault/_fault_segment.py`, `LoopStructural/modelling/features/_unconformity_feature.py`, `LoopStructural/modelling/features/_structural_frame.py`, `LoopStructural/modelling/features/fault/_fault_function.py`, `LoopStructural/modelling/features/builders/_base_builder.py`
  - Needs: T008
  - Wave: 4
  - Done when: `pytest tests/native_model/test_revisions.py -q` passes, and `pytest tests -q -x --ignore=tests/native_model` has no new failure.
  - Context: Follow `plan.md` D4 table and function list exactly.
    `_change_tracking.py`: `_RevisionList(list)` (bumps `owner._revision` in
    `append`, `extend`, `insert`, `remove`, `pop`, `clear`, `__setitem__`,
    `__delitem__`, `__iadd__`, `sort`, `reverse`), `revision_of`,
    `feature_objects`, `fault_objects`, `source_objects`; `mark_stale` and
    `record_sources` are stubs that raise `NotImplementedError` (T018).
    `BaseFeature`: `_revision = 0`, `_TRACKED_ATTRIBUTES` frozensets
    (subclasses extend with `|`), `__setattr__` (wrap a list for `regions`
    and `_faults`, then `object.__setattr__`, then bump if tracked),
    `__setstate__` (update `__dict__`, wrap the two lists). Profiles:
    `__setattr__` on `FaultProfileFunction` and `FaultDisplacement` that
    bumps except for `up_to_date`, `w`, `_revision`. `BaseBuilder`:
    property `_up_to_date` (storage `_up_to_date_flag`, class default
    `False`); bump when the new value is false, or false to true.

## Phase 3: Story 1, evaluate a built model natively (priority: P1)

- [x] T010 [P] [US1] [M] Test: the Python class `NativeModel` (D3).
  - Files: `tests/native_model/test_native_model_class.py`
  - Needs: T003, T004
  - Wave: 2
  - Done when: `pytest tests/native_model/test_native_model_class.py -q` fails (skips are not a pass: run it after `maturin develop`), then passes after T012.
  - Context: Use only `loop_model_core` (`NativeModel`, `FaultChain`,
    `GridField`, `NATIVE_MODEL_VERSION`). Build specs by hand: grid dict
    `{"origin", "nsteps", "step_vector", "local_origin": None,
    "local_rotation": None, "values"}`; block dict of 007
    (`side_epsilon`, `extension`, `exact`, `limit`, `step`). Tests:
    `NATIVE_MODEL_VERSION == 1`; an unknown key, a wrong `version` and a
    fault index above `fault_count` raise `ValueError` whose text names the
    key; `feature_values` equals `FaultChain.restore` then
    `GridField.values` at 100 random points; `updated({"features": {0:
    ...}})` changes the new snapshot and not the old one; an append index
    other than the next index raises; `model_ids` dtype is int64;
    `feature_gradients` returns `(array (N, 3), int)`.

- [x] T011 [P] [US1] [M] Test: native evaluation of the analytic cases, the switch and pickle (FR-002, FR-008, FR-011).
  - Files: `tests/native_model/test_evaluation.py`, `tests/native_model/test_settings.py`, `tests/native_model/test_pickle.py`
  - Needs: T004
  - Wave: 2
  - Done when: `pytest tests/native_model/test_evaluation.py tests/native_model/test_settings.py tests/native_model/test_pickle.py -q` fails before T013, then passes after T013.
  - Context: `test_evaluation.py` (fixture `native_on`): for `an_flat_layers`,
    `an_dipping_plane`, `an_fault_throw`, `an_fault_tip`,
    `an_erosional_unconformity`: `report = compare_engines("python-evaluation",
    "native-model", tier="same-field", cases=[id])`; `assert report.passed,
    report.summary()` (engines of T015; mark with `pytest.mark.skipif` if the
    engine name is not registered, and remove the skip in T015). Also: NaN
    points and points outside the box give the same result on and off;
    after one native call, `model._native is not None`.
    `test_settings.py`: setting `False`, env `LOOPSTRUCTURAL_NATIVE_MODEL=off`,
    `model._native_model_enabled = False`, and a monkeypatched
    `NATIVE_MODEL_VERSION = 99` (one warning, Python path) each give
    `model._native is None` after an evaluation. `test_pickle.py`: D11 row.

- [x] T012 [US1] [M] Rust: the Python class `NativeModel` (D3).
  - Files: `packages/loop_model_core/src/python.rs`
  - Needs: T007, T010
  - Wave: 4
  - Done when: after `maturin develop --release -m packages/loop_model_core/Cargo.toml`, `pytest tests/native_model/test_native_model_class.py -q` passes, and clippy with `--features python` passes.
  - Context: `#[pyclass(name = "NativeModel", frozen)] struct PyNativeModel
    { inner: Model }`. `#[new] fn new(spec)`: closed keys `version` (must be
    1), `block`, `bounds` (`origin`, `maximum`), `faults` (007
    `parse_fault`), `features` (list of dict or None; new `parse_feature`
    with keys `name`, `field` (`parse_grid`), `faults` (`indices`),
    `regions` (`parse_region`)), `groups` (list of `{"feature": int|None,
    "units": [[min, max, id], ...]}`). Wrap each fault and feature in
    `Arc`. `fn updated(&self, changes) -> Self`: keys `faults`,
    `features` (dict int to dict/None), `groups`, `bounds`; replace or
    append the next index; validate every fault index against the new
    count. Getters `fault_count`, `feature_count`. Methods of D3 use
    `read_points` and `guarded`; `Err(String)` becomes `ValueError`. Add
    `m.add("NATIVE_MODEL_VERSION", 1)` and the class to the module.

- [x] T013 [US1] [M] Python glue, routing, switch and pickle of the native model (D6, D7, D9, FR-011).
  - Files: `LoopStructural/modelling/core/_native_model.py`, `LoopStructural/modelling/core/geological_model.py`, `LoopStructural/modelling/features/_geological_feature.py`, `LoopStructural/__init__.py`
  - Needs: T009, T011, T012
  - Wave: 5
  - Done when: `pytest tests/native_model/test_evaluation.py tests/native_model/test_settings.py tests/native_model/test_pickle.py tests/native_model/test_revisions.py -q` passes (the `test_evaluation.py` same-field cases may skip until T015), and `pytest tests -q --ignore=tests/native_model` has no new failure.
  - Context: Follow `plan.md` D6, D7 and D9 exactly: `REQUIRED_NATIVE_MODEL_VERSION`,
    `NativeModelStaleError(LoopException)` (`LoopException` from
    `loop_common.utils`), `native_model_enabled`, frozen dataclasses
    `_Entry` and `_State`, fast path (one `current_epoch()` compare),
    `_sync` (steps 1 to 5, 3 tries, read-only node arrays), `_feature_spec`
    (007 `_grid`, `_region`, `restore_order`, cutter check),
    `feature_value`, `feature_gradient`, `model_ids`, `model_gradient`
    (groups tuple of OP10). Put each native call in a module function
    `_native_feature_values(native, index, points, threads)` (and one for
    each other method), so that a test can patch it (T019). In
    `GeologicalModel.__init__` add the 5 private attributes of D5; add
    `__getstate__` and `__setstate__` of D6. Add
    `LoopStructuralConfig.native_model: bool | None = None` with a docstring
    entry. Reuse `native_threads()` and the helpers of `_native_faults.py`;
    do not change that file.

- [x] T014 [US1] [M] Use the revision epoch in the per-call path of spec 007 (D8, OP7, FR-003).
  - Files: `LoopStructural/modelling/features/_native_faults.py`, `tests/fault_evaluation/conftest.py`
  - Needs: T013
  - Wave: 6
  - Done when: `pytest tests/fault_evaluation -q` passes with the native model on and with `LOOPSTRUCTURAL_NATIVE_MODEL=off`.
  - Context: `from loop_common._revision_counter import current_epoch`.
    In `chain_for` and `field_for`, after `native_enabled()`: `e =
    current_epoch()`; if the cache attribute (`_native_chain`,
    `_native_field`) exists and its first item is `e`, return the cached
    result with no spec and no token. Else run the present code and store
    `(e, token, refs, chain, faults, specs)` and `(e, token, refs, field)`
    (update each index that reads the cache: `cached[1]` is the token,
    and so on). `conftest.py`: an autouse fixture that sets
    `LoopStructuralConfig.native_model = False` (and restores it) when
    `request.module.__name__` ends with a name that starts with
    `test_native_` or is `test_concurrency`, so they keep testing the 007
    path.

- [x] T015 [US1] [M] Register the 009 engines and the stage file of spec 008 (D10, FR-013, SC-001).
  - Files: `tests/model_golden/engines.py`, `tests/model_golden/stages/009.yaml`, `tests/native_model/test_golden_009.py`, `tests/native_model/test_evaluation.py`
  - Needs: T013
  - Wave: 6
  - Done when: `pytest tests/model_golden/test_cases.py tests/native_model/test_evaluation.py -q` passes and `pytest -m golden_slow tests/native_model/test_golden_009.py -q` passes.
  - Context: Add `_native_model_engine(name, enabled)` and the two
    `register_engine` lines of `plan.md` D10 at the end of `engines.py`
    (`python-evaluation`: `enabled=False`; `native-model`: `enabled=True`;
    `NotSupported` if `loop_model_core` has no `NativeModel`). Stage file:
    `stage: "009"`, `exclude_tags: [fold, p1, p2]`, `cases:` the sorted
    output of `cases_without_tags(["fold", "p1", "p2"])` from
    `tests.model_golden.cases`. `test_golden_009.py`:
    `pytestmark = pytest.mark.golden_slow`; one test: `report =
    compare_engines("python-evaluation", "native-model", tier="same-field",
    stage="009")`; `assert report.passed, report.summary()`. Remove the
    `skipif` of T011 in `test_evaluation.py`. A failure: do not change a
    tolerance; report the records.

## Phase 4: Story 2, the public API does not change (priority: P1)

- [x] T016 [US2] [S] Test: public types and attributes with the native model on (FR-005).
  - Files: `tests/native_model/test_public_api.py`
  - Needs: T013
  - Wave: 6
  - Done when: `pytest tests/native_model/test_public_api.py -q` passes.
  - Context: Fixture `native_on` and `analytic_model("fault_throw")`
    (`conftest.py`). Assert: `isinstance(model["strati"], GeologicalFeature)`;
    `model["strati"].builder`, `.interpolator`, `.faults` (a `list`, its
    item is the `FaultSegment` `fault`), `.regions` (a `list`) are present;
    `model["strati"].evaluate_value(points)` equals
    `model.evaluate_feature_value("strati", points)` and, with the setting
    `False`, the Python result within `1e-8 * 1000`;
    `model["strati"].evaluate_gradient(points)` likewise within
    `1e-6 * |grad|`; `model.evaluate_model(points)` has dtype `int` and
    equal ids on and off. `points`: 1000 points from
    `np.random.default_rng(0).uniform([0, 0, 0], [1000, 1000, 500], (1000, 3))`.

## Phase 5: Story 3, change, then evaluate again (priority: P1)

- [x] T017 [P] [US3] [M] Test: change scenarios against a model built from the start (SC-005, FR-012, OP5).
  - Files: `tests/native_model/test_changes.py`
  - Needs: T004
  - Wave: 2
  - Done when: `pytest tests/native_model/test_changes.py -q` fails before T018, then passes after T018.
  - Context: Use `analytic_model(name, solver="lu")` for both models. Changes
    (each a test): fault displacement x 1.5 on `fault_throw`; one value
    point of `strati` (`builder.add_data_from_data_frame` with the changed
    row, `overwrite=True`); `regularisation` x 10 with
    `builder.update_build_arguments`; fault profile `gz` set to
    `smooth_peak` on `fault_throw`; unconformity value + 10 on
    `erosional_unconformity` (no field solved again: the solve count of the
    builders does not change). Steps: change model A, `A.update()`; build
    model B from the start with the change. Compare with
    `tests.model_golden.measures.capture` and `compare_results(..., tier="same-field")`:
    all records pass. Also compare A with the native model on and off. A
    write `A["strati"].interpolator.c[0] = 1.0` after an evaluation raises
    `ValueError` (OP4).

- [x] T018 [US3] [M] Apply the stale rules in `update()` (D5, FR-012).
  - Files: `LoopStructural/modelling/core/_change_tracking.py`, `LoopStructural/modelling/core/geological_model.py`, `LoopStructural/modelling/features/builders/_geological_feature_builder.py`
  - Needs: T013, T017
  - Wave: 6
  - Done when: `pytest tests/native_model/test_changes.py -q` passes, and `pytest tests -q` has no new failure.
  - Context: Follow `plan.md` D5 exactly. `mark_stale(model)`: (1) a changed
    box `(id(bounding_box), bounding_box._revision)` marks every builder
    stale and sets `model._native = None`; (2) a source (fault or fold
    frame from `source_objects`) with a record that differs from
    `revision_of(objects)` is changed; no record is not changed; (3) for
    each changed source, `g.builder.set_not_up_to_date(source)` for each
    feature `g` whose `builder.faults` holds it (identity), or whose fault
    members' `faults` hold it, or whose `builder.fold.foldframe` is it;
    add `g` to the work list if it is a fault or a fold frame; a set of
    `id` stops a cycle. An unconformity change is not a source.
    `record_sources(model)`: store each source revision and the box
    revision. `GeologicalModel.update()`: under `self._native_lock`,
    `mark_stale(self)`, the present loop, `record_sources(self)` (also on
    the progress-bar path before its `return`). Answer of the maintainer: in
    `_geological_feature_builder.py` reset `data_added` when the builder is set
    not up to date and when new data is added, so that a rebuild adds the
    changed data again (see plan.md Answers).

- [x] T019 [US3] [M] Test: evaluation and change in two threads (SC-006, FR-009, OP6).
  - Files: `tests/native_model/test_threads.py`
  - Needs: T018
  - Wave: 7
  - Done when: `pytest tests/native_model/test_threads.py -q` passes.
  - Context: Fixture `native_on`, `analytic_model("fault_throw", solver="lu")`.
    `old` = `evaluate_feature_value("strati", pts)` before; `new` = the same
    on a second model built with displacement x 1.5. Test 1, 100 runs: a
    `threading.Barrier(2)`; thread A evaluates; thread B sets
    `fault.displacement *= 1.5` and calls `update()`; restore the model
    after each run (set back, `update()`). Result of A: `allclose` to
    `old` or to `new` (`atol = 1e-8 * 1000`, NaN equal). Test 2: patch
    `_native_model._native_feature_values` with a wrapper that sets an event
    and waits for a second event; B changes the model while A waits; the
    result of A is `old`. Test 3: two threads evaluate at the same time and
    each result equals the serial result.

## Phase 6: Story 4, features that the native model does not hold (priority: P2)

- [x] T020 [US4] [M] Test: unsupported features and their dependents (FR-004, FR-007).
  - Files: `tests/native_model/test_unsupported.py`
  - Needs: T013
  - Wave: 6
  - Done when: `pytest tests/native_model/test_unsupported.py -q` passes.
  - Context: Cases: (1) `analytic_model("fold")`: the entry of `s0` has
    `index is None` in `model._native.features[id(model["s0"])]`, and the
    values of every feature with the setting on and off are equal (same
    function as T016: within `1e-8 * box size`); (2) a model with
    `analytic_model("fault_throw")` and one `LambdaGeologicalFeature`
    added with `model._add_feature`: evaluation works on and off;
    (3) `fault.faultfunction = lambda gx, gy, gz: gx * 0 + 1.0` (a Python
    profile): the fault entry and the entry of `strati` have `index is None`
    and a `reason`; values on and off are equal. Each case uses fixture
    `native_on`, then repeats the evaluation with the setting `False`.

## Phase 7: Finish

- [x] T021 [P] [US1] [M] CI: run the native model tests with the switch on and off, and smoke-test the wheel (FR-010, SC-004).
  - Files: `.github/workflows/native.yml`, `.github/workflows/model-core-wheels.yml`
  - Needs: T012
  - Wave: 5
  - Done when: `python -c "import yaml,sys; [yaml.safe_load(open(f)) for f in sys.argv[1:]]" .github/workflows/native.yml .github/workflows/model-core-wheels.yml` exits 0, and the diff has only the steps below.
  - Context: `native.yml`, job `wheel`, step "Install, build and test":
    after `python -m pytest tests/fault_evaluation -q` add
    `python -m pytest tests/native_model -q` and
    `LOOPSTRUCTURAL_NATIVE_MODEL=off python -m pytest tests/fault_evaluation tests/native_model -q`.
    `model-core-wheels.yml`, the smoke step (`if: matrix.platform.smoke`):
    add a Python line that makes `loop_model_core.NativeModel` with one
    feature (a 2 x 2 x 2 grid with values `0..7`, no fault, no region), one
    group, and checks that `feature_values(0, np.array([[0.5, 0.5, 0.5]]), 1)`
    is finite. Keep the present smoke check.

- [x] T022 [P] [US1] [S] Document `NativeModel` in the package README.
  - Files: `packages/loop_model_core/README.md`
  - Needs: T012
  - Wave: 5
  - Done when: `README.md` has a section "Native model" with the spec dict, `updated`, the 4 evaluation methods and `NATIVE_MODEL_VERSION`.
  - Context: Copy from `plan.md` D3: the class signature block and the
    spec JSON. Say in ASD-STE100: a `NativeModel` is read only; `updated`
    returns a new snapshot that shares the parts that did not change;
    LoopStructural makes it from the built Python model; the switch is
    `LoopStructuralConfig.native_model` or `LOOPSTRUCTURAL_NATIVE_MODEL`.

- [x] T023 [US1] [M] Measure SC-002 and SC-003 on the 94-fault model.
  - Files: `benchmarks/native_model/__init__.py`, `benchmarks/native_model/timing.py`, `specs/009-native-model-evaluation/measurements.md`
  - Needs: T014
  - Wave: 7
  - Done when: `python -m benchmarks.native_model.timing --write specs/009-native-model-evaluation/measurements.md` exits 0, and `measurements.md` has a section "After spec 009" with both values, the CPU, the thread settings and the commit.
  - Context: Use `benchmarks.fault_evaluation.many_faults.build()` and
    `points(count)`. SC-002: one warm-up call, then 10 000 calls of
    `model["strati"].evaluate_value(p)` with `p = points(3)`; record the
    total time (target < 1 s). SC-003: median of 5 `model.evaluate_model(points(5000))`
    after one warm-up (target <= 0.07 s). Also record both with
    `native_model = False` (the 007 path, for reference). CPU from
    `/proc/cpuinfo` (model name), `RAYON_NUM_THREADS`, `OMP_NUM_THREADS`,
    `git rev-parse HEAD`. If a target fails: record it, write the
    `cProfile` top 15 lines of SC-002 in the section, and report. Do not
    change a target.

- [x] T024 [Finish] [M] Record the changes, then run the merge gates with the native model on and off (FR-005, SC-004, OP9).
  - Files: `COMPAT.md`, `ROADMAP.md`
  - Needs: T001, T002, T003, T004, T005, T006, T007, T008, T009, T010, T011, T012, T013, T014, T015, T016, T017, T018, T019, T020, T021, T022, T023
  - Wave: 8
  - Done when: `ruff check LoopStructural packages && pytest` passes, `LOOPSTRUCTURAL_NATIVE_MODEL=off pytest` passes, and the result of `.github/workflows/qgis-compat.yml` (run with `gh workflow run` on the branch, or "not run" and the reason) is in the pull request text.
  - Context: `COMPAT.md`, section "Migration notices": one entry for each
    internal change: `BaseFeature.__setattr__` and `_RevisionList` for
    `regions` and `faults`; `BaseBuilder._up_to_date` is a property;
    `DiscreteInterpolator.c` is a property; node arrays are read-only after
    a native copy (OP4); `update()` builds again the features that a
    changed fault acts on (FR-012, OP3); the 007 cache tuples
    `_native_chain` and `_native_field` start with the epoch. `ROADMAP.md`:
    a dated decision entry: Stage 5 step 1 (spec 009) done; specs 009 to 011
    ship in 1.x, on by default when `loop-model-core` is installed (C-006);
    the Python path of a stage is removed in the next stage (C-003). Fix
    only failures caused by this spec. If the QGIS job fails, stop and
    report the plugin calls (OP9).

## Wave table

| Wave | Tasks | Tier [S] | Tier [M] |
|---|---|---|---|
| 1 | T001, T002, T003, T004 | 2 | 2 |
| 2 | T005, T006, T010, T011, T017 | 0 | 5 |
| 3 | T007, T008 | 0 | 2 |
| 4 | T009, T012 | 0 | 2 |
| 5 | T013, T021, T022 | 1 | 2 |
| 6 | T014, T015, T016, T018, T020 | 1 | 4 |
| 7 | T019, T023 | 0 | 2 |
| 8 | T024 | 0 | 1 |

## Critical path

T002 -> T006 -> T008 -> T009 -> T013 -> T018 -> T019 -> T024

## Dependencies

- Setup: T001 (start check), T002 (counter), T003 (Rust types and stubs)
  and T004 (test package) start at once.
- Rust: T003 -> T005 (test) -> T007 (evaluation) -> T012 (Python class,
  also needs the test T010).
- Revisions: T002, T004 -> T006 (test) -> T008 (box, interpolator) -> T009
  (features, faults, profiles, builders).
- Story 1: T009, T011, T012 -> T013 (glue and routing) -> T014 (007 path
  with the epoch) and T015 (engines, stage file, golden test). T021 and
  T022 need only T012. T023 (timing) needs T014.
- Story 2: T013 -> T016.
- Story 3: T017 (test) and T013 -> T018 (stale rules in `update()`) ->
  T019 (threads).
- Story 4: T013 -> T020.
- T024 (COMPAT, ROADMAP, gates on and off, QGIS job) needs all.
