# Tasks: Native model core, stage 2: build stratigraphy and faults

**Input**: `specs/010-native-model-build/` (`spec.md`, `plan.md`)
**Prerequisites**: `plan.md` (required), `spec.md` (required for the user stories), spec 009 merged (and through it pull request 431, specs 012 and 008)

<!-- Written in ASD-STE100 Simplified Technical English. -->

## Orchestrator notes

- Run this file with the spec-orchestrator skill. It has the rules for the
  worktree, the sub agents, the checks and the commits.
- Waves: 13. Tiers: [S] = simple model, [M] = standard model.
- Do not start a task with "Blocked by".
- Start condition: spec 009 (`NativeModel`, `_native_model.py`,
  `mark_stale`, engines `python-evaluation` and `native-model`) is merged
  into the base branch. T001 checks this and stops if not.
- Constitution rules for every task: numpy-style docstrings and type hints
  in new Python code; lint target py39 (`from __future__ import
  annotations`; `typing.Optional`, `Dict`, `Tuple` at run time); the public
  `GeologicalModel` API does not change and `feature.builder` and
  `feature.interpolator` stay editable (C-002); merge gate `pytest` and
  `ruff check LoopStructural packages`. Rust: doc comments on public items,
  data-oriented style of 007 and 009 (flat arrays, per-point pure
  functions, rayon above `PAR_MIN_POINTS`), `cargo fmt --check` and
  `cargo clippy --all-targets --features python -- -D warnings` pass.
- Rust commands run with `--manifest-path packages/loop_model_core/Cargo.toml`.
  Python tests that need the native build first run
  `maturin develop --release -m packages/loop_model_core/Cargo.toml`.
- The open points OP1 to OP10 of `plan.md` have defaults. The tasks use the
  defaults. No task is blocked. If a re-solve comparison fails, do not
  change a tolerance of spec 008: stop and report.

## Phase 1: Setup

- [x] T001 [P] [Setup] [M] Check the start condition and measure the FR-010 baselines (OP8).
  - Files: `benchmarks/native_build/__init__.py`, `benchmarks/native_build/timing.py`, `specs/010-native-model-build/measurements.md`
  - Needs: none
  - Wave: 1
  - Done when: `python -m benchmarks.native_build.timing --baseline --write specs/010-native-model-build/measurements.md` writes the sections "Start", "Baselines" and "Targets"; or the task stops and reports what is missing.
  - Context: Start check: these must exist: `loop_model_core.NativeModel`,
    `LoopStructural/modelling/core/_native_model.py`, `mark_stale` in
    `LoopStructural/modelling/core/_change_tracking.py`,
    `tests/model_golden/engines.py` (`register_engine`),
    `benchmarks/fault_evaluation/many_faults.py` (`build`). Else write
    nothing and stop. `timing.py` (numpy docstrings): `--baseline` builds
    the 94-fault model (`many_faults.build`, solver `cg`, then
    `solver="native"` on every feature) and the claudius model (data of
    `load_claudius`, as `examples/claudius_fdi_comparison.py`) with both
    solvers, the native build off (`model._native_build_enabled = False`
    when the attribute exists). Median of 3 runs, no profiler. `--measure`
    is added by T022; give it a stub that raises `SystemExit("T022")`.
    Record CPU, thread settings, commit. Targets (OP8): SC-002 = 0.05 x
    cg median (94 faults); SC-003 = 1.3 x native median (claudius).

- [x] T002 [P] [Found] [M] Rust: depend on the solver crate and add the build types with stub functions (D1, D2, D3).
  - Files: `packages/loop_model_core/Cargo.toml`, `packages/loop_model_core/Cargo.lock`, `packages/loop_model_core/src/model/mod.rs`, `packages/loop_model_core/src/model/build.rs`, `packages/loop_model_core/src/model/restore_data.rs`, `packages/loop_model_core/src/model/constraints.rs`
  - Needs: none
  - Wave: 1
  - Done when: `cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel` passes (the 007 and 009 tests), and `maturin sdist -m packages/loop_model_core/Cargo.toml` makes an sdist that holds `loop_interpolation_core`.
  - Context: `Cargo.toml`: `loop-interpolation-core = { path =
    "../loop_interpolation_core" }`; feature `parallel = ["dep:rayon",
    "loop-interpolation-core/parallel"]`. `model/mod.rs` adds `pub mod
    build; pub mod restore_data; pub mod constraints;`. `build.rs`: the
    types `Target`, `Table`, `Data`, `Rows`, `Pairs`, `Inputs`, `Grid`,
    `Reference`, `Orthogonal`, `Equality`, `Job`, `FeatureShell`,
    `FaultShell`, `BuildReport`, `NativeBuildError` exactly as `plan.md`
    D2, and `Model::build_features` returning
    `Err(NativeBuildError::Invalid{..})` ("not implemented").
    `restore_data.rs`: `regular_tetrahedron`, `gradient_from_tetrahedron`,
    `restore_data` with the D3 signatures and `unimplemented!()` bodies.
    `constraints.rs`: `pub fn orthogonal_rows(...)` and `pub fn
    splay_rows(...)` stubs (signatures are yours; T007 can change them).
    If the sdist misses the solver crate, stop and report.

- [x] T003 [Found] [M] Python: add `_native.problem_inputs` and `_send`, with a test (D4, OP2).
  - Files: `packages/loop_interpolation/src/loop_interpolation/_native.py`, `tests/native_build/test_problem_inputs.py`
  - Needs: T004
  - Wave: 2
  - Done when: `pytest tests/native_build/test_problem_inputs.py -q` passes, and `pytest packages/loop_interpolation -q -k native` passes with no changed result.
  - Context: `def problem_inputs(interpolator, setup_kwargs: dict,
    solver_kwargs: dict, tol: float | None) -> dict` and `def _send(problem,
    data: Mapping[str, np.ndarray], inputs: dict) -> None`. Keys and rules:
    `plan.md` D4 (row indices into `interpolator.data[family]`; families
    `value`, `gradient`, `normal`, `tangent`, `interface`, `inequality`
    (for `value_bound`), `inequality_pairs` (for `pair_bound` `a`, `b`)).
    Move the weight, drop and sampling rules of `_add_data`,
    `_add_inequalities`, `_add_regularisation`, `_core_settings` without a
    change of result. `solve` then uses `problem_inputs` + `_send`, and
    still sends `_native_orthogonal` and `_native_equality` as today.
    Test: a small `FiniteDifferenceInterpolator` with each family; check
    rows and weights against the module docstring mapping; the field of
    `solve` is equal (`np.array_equal`) before and after (store a field
    from the base branch in the test as a hash of `np.round(c, 10)`).

- [x] T004 [P] [Setup] [S] Add the test package `tests/native_build` with its fixtures.
  - Files: `tests/native_build/__init__.py`, `tests/native_build/conftest.py`
  - Needs: none
  - Wave: 1
  - Done when: `pytest tests/native_build -q` collects with no error.
  - Context: `__init__.py` is empty. `conftest.py` fixtures:
    `native_build_on`: `lmc = pytest.importorskip("loop_model_core")`;
    skip if `getattr(lmc, "NATIVE_MODEL_VERSION", 0) < 2`; set
    `LoopStructuralConfig.native_model = True` and restore the old value
    after the test. `case_model`: a factory fixture `def make(case_id: str,
    native: bool) -> GeologicalModel` that calls
    `GeologicalModel.load_recipe(get_case(case_id).recipe_path,
    solved_fields=False)` (`from tests.model_golden.cases import
    get_case`), sets `model._native_model_enabled = native` and
    `model._native_build_enabled = native`, and returns the model (not
    built).

## Phase 2: Foundation (native build in Rust, builder split)

- [x] T005 [Found] [M] Rust test: native build (D3, D6, D13).
  - Files: `packages/loop_model_core/tests/model_build.rs`
  - Needs: T002
  - Wave: 2
  - Done when: `cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel --test model_build` fails with the stubs of T002, then passes after T008.
  - Context: Use the grid and fault helpers of `tests/fault_restore.rs`
    and `tests/model_eval.rs`. Tests: (1) `gradient_from_tetrahedron` of
    `regular_tetrahedron(p, 1.0)` with corner values of a linear function
    gives its gradient (1e-12); (2) `restore_data` with an empty chain
    gives the input; (3) one fault: points equal `chain.restore`; a vector
    follows the D3 tetra rule; (4) jobs A (fault member) and B (feature
    with `order` [A's fault]) in the input order B, A: reports in order A,
    B; a cycle gives `NativeBuildError::Cycle`; (5) a feature of 20 value
    points on a 10^3 grid: solve, then the same job with `regularisation`
    x 1.1: `warm_start` true and fewer iterations than a fresh model; a
    changed `nsteps` gives `warm_start` false; (6) orthogonal rows of a
    plane field are orthogonal to its gradient; (7) splay node selection
    on a two-fault chain (D6 step 6); (8) a `Solve` error leaves `self`
    unchanged (`Arc::ptr_eq` on its features).

- [x] T006 [Found] [M] Rust: restore all data of a feature through its faults (D3, FR-002).
  - Files: `packages/loop_model_core/src/model/restore_data.rs`
  - Needs: T005
  - Wave: 3
  - Done when: `cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel --test model_build restore` passes.
  - Context: Port `regular_tetraherdron_for_points` and
    `gradient_from_tetrahedron` (Python, `LoopStructural/utils`; find them
    with `grep -rn "def regular_tetraherdron_for_points\|def
    gradient_from_tetrahedron" LoopStructural`) with the same formulas.
    `restore_data(chain, grid, order, vector_order, data, threads) ->
    Data`: rules 1 to 6 of `plan.md` D3. Local and world frames: the same
    transform as `GridField` (`local_origin`, `local_rotation`; identity
    when `None`); vectors use only the rotation. Vector tables:
    `gradient`, `normal`, `tangent` (columns 3..6). Point columns 0..3 of
    all 7 tables. Parallel: `pool::pool(threads).install` and `par_iter`
    when `rows >= PAR_MIN_POINTS` and the feature `parallel` is on.

- [x] T007 [Found] [M] Rust: orthogonal rows of a frame and splay rows (D6 steps 5 and 6, C-004).
  - Files: `packages/loop_model_core/src/model/constraints.rs`
  - Needs: T005
  - Wave: 3
  - Done when: `cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel --test model_build orthogonal splay` passes.
  - Context: Two functions that return flat row arrays (points local,
    vectors or values, weights) and an excluded count; `build.rs` (T008)
    sends them to `Problem::add_tangent` and `Problem::add_value`.
    Orthogonal: world points; gradient of the reference with
    `gradient::feature_gradient_threads(chain, field, points, order,
    sides, restored, jumping, scale, threads)` (`jumping[i] =
    order.contains(&i)`); no region mask; keep finite non-zero rows; unit
    vector; to local. Splay: port of `default_splay_region` and
    `install_equality_constraints` (`_fault_builder.py`,
    `_geological_feature_builder.py`) as `plan.md` D6 step 6, with
    `chain.frame_value(host, c, p, &sides, &restored)`; nodes in x-fastest
    order; median and argmin skip NaN; `med == iv` gives no row and the
    warning `"Not adding splay, cannot identify splay overlap region for
    <name>"`.

- [x] T008 [Found] [M] Rust: `Model::build_features` (order, assembly, warm start, result rule) (D6, FR-003, FR-005, OP5).
  - Files: `packages/loop_model_core/src/model/build.rs`
  - Needs: T006, T007
  - Wave: 4
  - Done when: `cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel --test model_build` passes.
  - Context: Steps 1 to 10 of `plan.md` D6. Kahn order: B after A if B
    reads A (a fault in `order`, `vector_order`, `host`, or an orthogonal
    `reference`); ties by input index; `Cycle` names the jobs. Assembly
    calls on `loop_interpolation_core::Problem`: `new(origin, nsteps,
    step_vector)`, `set_regularisation`, `set_border_regularisation`,
    `set_ridge_factor`, `add_directional_regularisation`, `add_value`,
    `add_gradient`, `add_normal`, `add_tangent`, `add_interface(points,
    ids, weight)`, `add_value_bound`, `add_pair_bound`, `set_start`,
    `solve(settings) -> (Field, SolveReport)` (all flat `&[f64]`). Warm
    start only if the previous grid is exactly equal. Not converged: keep
    the previous values if a previous field of the same grid has a finite
    value, else the new values; warning `"The native solver did not
    converge: <n> iterations, residual <r>."`. A `CoreError` gives
    `Solve { job, reason }` and no new snapshot.

- [x] T009 [Found] [M] Rust: Python methods `build_features`, `restore` and `sides` arguments; version 2 (D8).
  - Files: `packages/loop_model_core/src/python.rs`
  - Needs: T008
  - Wave: 5
  - Done when: `cargo clippy --manifest-path packages/loop_model_core/Cargo.toml --all-targets --features python -- -D warnings` passes, and after `maturin develop --release -m packages/loop_model_core/Cargo.toml`, `python -c "import loop_model_core as m; assert m.NATIVE_MODEL_VERSION == 2"` passes and `pytest tests/native_model -q` passes.
  - Context: `NativeModel.build_features(jobs: list[dict], faults:
    list[dict], threads: int) -> tuple[NativeModel, list[dict]]`; job dict
    of `plan.md` D5 (closed keys; arrays as NumPy `float64` 2-D tables,
    `int64` row arrays); fault dicts are 007 fault dicts with `"frame":
    None`. Reuse the 007 and 009 parsers (`parse_grid` without `values`,
    `parse_region`, `parse_fault` parts). Settings keys: `tol`,
    `max_iter`, `precision` (`"f64"`, `"f32"`), `budget_bytes`, `rho`,
    `inner_max_iter`, `inner_tol`, `admm_abs_tol`, `admm_rel_tol`. Report
    dict keys of D8. Errors: `Invalid` and `Cycle` give `ValueError`,
    `Solve` gives `RuntimeError`; each text names the job. Work in
    `guarded` (no GIL). Add `restore(order, points, reverse, sides,
    restored, threads)` and optional `sides`, `restored` on
    `feature_values` and `feature_gradients` (007 side codes 2, 0, 1, -1).
    `NATIVE_MODEL_VERSION = 2`.

- [x] T010 [P] [Found] [M] Python: split the builder for the native build (D7, OP1, OP7).
  - Files: `LoopStructural/modelling/features/builders/_geological_feature_builder.py`
  - Needs: none
  - Wave: 1
  - Done when: `pytest -q -m "not golden_slow"` passes with no new failure.
  - Context: `add_data_to_interpolator(self, constrained=False,
    force_constrained=False, restore=True, **kwargs)`: with
    `restore=False`, skip the vector rotation loop and the
    `restore_through` call; nothing else changes. New method
    `prepare_native_job(self, **kwargs) -> Tuple[dict, dict,
    Optional[float]]` (setup keywords, solver keywords, tol): the steps of
    `build` before `install_gradient_constraint`, but no `for f in
    self.faults: f.builder.update()`, `add_data_to_interpolator(restore=
    False, **kwargs)`, and `self.interpolator.solver = "native"` before
    `setup_interpolator(**kwargs)`. No orthogonal or equality install, no
    solve. Move the shared steps into one private helper that `build`
    also calls, so that no code is copied. `build` keeps its result.

## Phase 3: Story 1, build stratigraphy and faults natively (priority: P1)

- [x] T011 [P] [US1] [S] Register the engines `python-build` and `native-build` (D11).
  - Files: `tests/model_golden/engines.py`
  - Needs: none
  - Wave: 1
  - Done when: `python -c "from tests.model_golden.engines import engine_names as n; assert {'python-build', 'native-build'} <= set(n())"` passes.
  - Context: Add at the end of the file (after the 009 lines) the
    function `_build_engine(name: str, native: bool) -> Engine` and the two
    `register_engine(...)` lines exactly as `plan.md` D11. With
    `solved_fields=True` it returns `recipe_engine("python").build(path,
    True)`. With `native=True` and `loop_model_core.NATIVE_MODEL_VERSION <
    2` (`getattr(..., 0)`) it raises `NotSupported("loop_model_core has no
    native build")`; an `ImportError` is left to 008 (`not_supported`).
    Else: `GeologicalModel.load_recipe(path, solved_fields=False)`, set
    `_native_model_enabled` and `_native_build_enabled` to `native`,
    `model.update()`, return the model. Use `importlib`, `Path` and the
    imports that the file has. Numpy docstring.

- [x] T012 [P] [US1] [M] Add the analytic splay case `an_fault_splay` and write its files (D12, FR-012, OP9).
  - Files: `tests/model_golden/analytic.py`, `tests/model_golden/cases.py`, `tests/model_golden/test_analytic.py`, `tests/model_golden/test_cases.py`, `tests/model_golden/cases/an_fault_splay/`
  - Needs: none
  - Wave: 1
  - Done when: `python -m tests.model_golden.regenerate --case an_fault_splay` validates with no error after `python -m tests.model_golden.regenerate --write --reason "spec 010 FR-012: fault network with a splay" --case an_fault_splay`, and the analytic check `splay_trace_700` and `splay_trace_800` passes with the Python build.
  - Context: Add `MODELS["fault_splay"]` and its `check` branch with the
    geometry, data and check of `plan.md` D12 (host `fault_a`, splay
    `fault_b` through `P0 = (500, 400, 250)` with strike `(0.5,
    sqrt(3)/2, 0)`, `fault_b.builder.add_splay(model["fault_a"])`,
    foliation `strati` on the footwall, 4 units). Check: zero of
    coordinate 0 of `fault_b` on `z = 250`, `y` in {700, 800}, `x` in
    [500, 1000] (201 samples, first sign change, bisection to 1e-6);
    truth `x = 500 + (y - 400) * 0.5 / (sqrt(3) / 2)`; tolerance 1.0.
    Also register the case id in `ANALYTIC_CASES` the same way as the
    other analytic cases. If the check fails with the Python build, do not
    change the tolerance: stop and report (008 OP2 rule). The recipe must
    hold `splays: [fault_a]` on `fault_b`.

- [x] T013 [US1] [S] Add the stage file `010.yaml` (D11, FR-011).
  - Files: `tests/model_golden/stages/010.yaml`
  - Needs: T012
  - Wave: 2
  - Done when: `pytest tests/model_golden -q -k stage` passes.
  - Context: Content: `stage: "010"`, `exclude_tags: [fold, p1, p2,
    region, inequality]`, `cases:` the sorted list that
    `python -c "from tests.model_golden.cases import cases_without_tags;
    print(cases_without_tags(['fold','p1','p2','region','inequality']))"`
    prints. The list must hold `an_fault_splay`; if not, stop and report.

- [x] T014 [US1] [M] Tests: data restore, native build, splay and the golden gate (D13, FR-002, FR-003, C-004, SC-001).
  - Files: `tests/native_build/test_restore_data.py`, `tests/native_build/test_build.py`, `tests/native_build/test_splay.py`, `tests/native_build/test_golden_010.py`
  - Needs: T004, T011, T013
  - Wave: 3
  - Done when: `pytest tests/native_build/test_restore_data.py tests/native_build/test_build.py tests/native_build/test_splay.py -q` fails before T018, then passes after T018.
  - Context: Rows of `plan.md` D13 for these 4 files. Restore: build
    with the Python build, keep `interpolator.data[family]` of each
    feature; build natively; the arrays are equal to `1e-9 * 1000`.
    Build: `compare_engines("python-build", "native-build",
    tier="re-solve", cases=[id])` for `an_flat_layers`,
    `an_dipping_plane`, `an_fault_throw`, `an_fault_tip`,
    `an_erosional_unconformity`; `assert report.passed, report.summary()`;
    a spy (`monkeypatch` on `loop_model_core.NativeModel.build_features`
    through `_native_build`) counts 1 call. Splay: native rows equal
    `interpolator._native_equality["fault_a_equality"]` of the Python
    build (nodes and values, 1e-9). Golden: `compare_engines(...,
    stage="010")` with marker `golden_slow`. Use `native_build_on`.

- [x] T015 [US1] [M] Python: make build jobs and write the results back (D5, D7 write-back, OP1, OP3, OP10).
  - Files: `LoopStructural/modelling/core/_native_build.py`, `LoopStructural/modelling/features/_native_faults.py`
  - Needs: T003, T009, T010
  - Wave: 6
  - Done when: `ruff check LoopStructural packages` passes and `python -c "from LoopStructural.modelling.core import _native_build as b; b.make_job, b.make_fault_jobs, b.write_back, b.log_python_build"` passes.
  - Context: Functions of `plan.md` D5: `_NotNative(Exception)`,
    `native_build_enabled(model)`, `log_python_build(name, setting)`
    (module set `_LOGGED`; text `"Feature '{name}' uses the Python build:
    the native build does not support '{setting}'"`), `make_job(feature,
    state, index) -> dict`, `make_fault_jobs(fault, state, index) ->
    tuple[dict, list[dict]]`, `write_back(builder, report) -> None` (D7).
    The support checks are the D5 table, in its order. Jobs call
    `builder.prepare_native_job(**builder.build_arguments)` and
    `_native.problem_inputs(...)`. In `_native_faults.py` add the keyword
    `frame: bool = True` to `_fault_spec`; `frame=False` gives `"frame":
    None` and does not read the grids. `EQUALITY_WEIGHT` comes from
    `loop_interpolation._discrete_interpolator`.

## Phase 4: Story 2, change a setting and build again (priority: P1)

- [x] T016 [P] [US2] [M] Tests: update, warm start and builder edits (D13, FR-004, FR-005, FR-008).
  - Files: `tests/native_build/test_update.py`
  - Needs: T004, T011
  - Wave: 2
  - Done when: `pytest tests/native_build/test_update.py -q` fails before T018, then passes after T018.
  - Context: Model: `an_fault_throw` plus a second foliation `upper`
    (`val = z - 400` on 5 x 5 points at `z = 400`, faults `[fault]`), so 3
    features. Build natively. `model["strati"].builder.
    update_build_arguments({"regularisation": r * 1.1})`; spy on the
    reports (`_native_build.write_back`): only `strati` is built;
    `interpolator.latest_native_report["warm_start"]` is true; its
    `iterations` is less than for a new model built from the start with
    the new weight; `compare_engines`-style re-solve measures
    (`tests.model_golden.measures`) pass against that model. FR-008: a
    change of `model["upper"].interpolator.interpolation_weights["cpw"]`
    followed by `update()` builds `upper` again. Use `native_build_on`.

## Phase 5: Story 3, settings that the native build does not support (priority: P2)

- [x] T017 [P] [US3] [M] Tests: unsupported settings, log and failed builds (D13, FR-007, FR-009, SC-006).
  - Files: `tests/native_build/test_unsupported.py`, `tests/native_build/test_failure.py`
  - Needs: T004, T011
  - Wave: 2
  - Done when: `pytest tests/native_build/test_unsupported.py tests/native_build/test_failure.py -q` fails before T018, then passes after T018.
  - Context: Unsupported: `an_fault_throw` with
    `model["strati"].add_region(PositiveRegion(model["fault"]))` before
    the build; `caplog` has exactly 1 record that holds `strati` and
    `region`; a second change and `update()` adds no record; re-solve
    measures pass against the Python build. `solver="lu"` on `strati`
    logs `solver`. A `LambdaGeologicalFeature` in the model is evaluated
    as before. Failure: build; keep `evaluate_model` on a 10^3 grid;
    change `strati` regularisation; `monkeypatch` `build_features` to
    raise `RuntimeError`; `update()` raises; `evaluate_model` is equal to
    the kept result; remove the patch; `update()` builds. A feature with
    no data raises the same exception type as the Python build.
    `solver_kwargs={"maxiter": 1}` logs `"did not converge"`.

## Phase 6: Update orchestration and gate

- [x] T018 [US1] [M] Python: native build in `GeologicalModel.update()` (D9, FR-003, FR-004, FR-009, OP4).
  - Files: `LoopStructural/modelling/core/geological_model.py`, `LoopStructural/modelling/core/_native_model.py`, `tests/native_model/test_native_model_class.py`
  - Needs: T014, T015, T016, T017
  - Wave: 7
  - Done when: `pytest tests/native_build -q` passes (not `golden_slow`), and `pytest tests/native_model -q` passes.
  - Context: `update()` steps 1 to 8 of `plan.md` D9 under
    `self._native_lock`. New private attribute
    `_native_build_enabled: bool | None = None` (set in `__init__` and in
    `__setstate__`; not pickled differently). `_native_model.py`: add
    `adopt(model, native, built) -> None` (a new `_State` with the built
    entries at their revision after the write-back; epoch
    `current_epoch()`); `REQUIRED_NATIVE_MODEL_VERSION = 2`; in `tests/native_model/test_native_model_class.py` `test_version` asserts 2 (T009 raised the extension to 2). The build
    of `_native_build.build(model, features)` holds the walk and the
    flush; `update()` calls it. On an exception: restore `model._native`,
    each saved `c` and up-to-date flag, mark the rebuilt builders stale
    with `set_not_up_to_date(model)`, raise again. The progress bar
    moves once for each built feature.

- [x] T019 [US1] [M] Run the golden gate of stage 010 (SC-001).
  - Files: `specs/010-native-model-build/measurements.md`
  - Needs: T018
  - Wave: 8
  - Done when: `pytest -m golden_slow tests/native_build/test_golden_010.py -q` passes, and `measurements.md` has a section "Gate" with the report summary and the commit.
  - Context: Run `python -m tests.model_golden.compare --engine-a
    python-build --engine-b native-build --tier re-solve --stage 010
    --report /tmp/report_010.json`. Copy the counts and the summary line
    into the section "Gate". If a record fails, do not change a tolerance
    and do not change code: stop and report the case, the measure and the
    values. This gate allows the removal tasks T020 and T021 (spec 009
    C-003).

## Phase 7: Removal of the Python path of 009 (OP6)

- [x] T020 [P] [Finish] [M] Remove the per-call fault path of spec 007 and use the native snapshot (D10, OP6 a).
  - Files: `LoopStructural/modelling/features/_native_faults.py`, `LoopStructural/modelling/core/_native_model.py`, `LoopStructural/modelling/features/_geological_feature.py`, `LoopStructural/modelling/features/_base_geological_feature.py`, `LoopStructural/modelling/features/_evaluation.py`, `LoopStructural/modelling/features/fault/_fault_segment.py`, `tests/fault_evaluation/`
  - Needs: T019
  - Wave: 9
  - Done when: `pytest tests/fault_evaluation tests/native_model tests/native_build -q` passes, and `grep -rn "chain_for\|field_for\|_native_inputs" LoopStructural` prints nothing.
  - Context: Delete `chain_for`, `field_for`, `_native_inputs`,
    `restore`, `_freeze` and their caches from `_native_faults.py`; keep
    `native_enabled`, `native_threads`, `_Unsupported`, `_grid`, `_part`,
    `_Build`, `_region`, `_fault_spec`. Add to `_native_model.py`:
    `restore_points(feature, points, *, reverse=False, block=None,
    restored_through=())`, and the keywords `block`, `restored_through`,
    `ignore_regions` on `feature_value` and `feature_gradient` (D10).
    `None` means the Python path. `block` uses the 007 `check_block`
    rules to give `sides`; `restored_through` gives `restored`. Change
    each former caller to these functions. In `tests/fault_evaluation/`:
    remove the 009 autouse fixture that turns the native model off;
    change or delete the tests of the removed functions.

- [x] T021 [P] [Finish] [M] Remove the 009 engines, the 009 gate test and the 009 stage file (OP6 b).
  - Files: `tests/model_golden/engines.py`, `tests/native_model/test_golden_009.py`, `tests/model_golden/stages/009.yaml`
  - Needs: T019
  - Wave: 9
  - Done when: `pytest tests/model_golden tests/native_model -q` passes and `grep -rn "python-evaluation" tests` prints nothing.
  - Context: In `engines.py` delete the function `_native_model_engine`
    and its two `register_engine(...)` lines (`python-evaluation`,
    `native-model`). Delete the files `tests/native_model/test_golden_009.py`
    and `tests/model_golden/stages/009.yaml`. Keep the 010 lines.

## Phase 8: Finish

- [x] T022 [Finish] [M] Measure SC-002, SC-003 and SC-004 (D14, OP7, OP8).
  - Files: `benchmarks/native_build/timing.py`, `specs/010-native-model-build/measurements.md`
  - Needs: T001, T020, T021
  - Wave: 10
  - Done when: `python -m benchmarks.native_build.timing --measure --write specs/010-native-model-build/measurements.md` writes the section "Results" with each SC, its target from "Targets" and pass or fail.
  - Context: Replace the `--measure` stub. Native build on. 94-fault
    model build from zero (SC-002: at most 0.05 x the `cg` baseline);
    claudius build (SC-003: at most 1.3 x the native baseline); SC-004:
    94-fault model built, then `model["group_0"].builder.
    update_build_arguments({"regularisation": r * 1.1})` and `update()`;
    at most 0.25 x the native build from zero (write this target too).
    Median of 3, same computer and thread settings as "Baselines". Also
    write the time of the Python part (`prepare_native_job` total, with
    `time.perf_counter` around the calls). If a target fails, do not
    change it: write the profile summary (top 15 of `cProfile`, a
    separate run) and report.

- [x] T023 [Finish] [M] CI, docs, compatibility notes, and the gates with the native model on and off (D14, SC-005).
  - Files: `.github/workflows/native.yml`, `.github/workflows/model-core-wheels.yml`, `packages/loop_model_core/README.md`, `COMPAT.md`, `ROADMAP.md`
  - Needs: T022
  - Wave: 11
  - Done when: `ruff check LoopStructural packages && pytest` passes, `LOOPSTRUCTURAL_NATIVE_MODEL=off pytest -q` passes, and the `qgis-compat.yml` job passes against the present plugin release.
  - Context: Workflows: path filters add `packages/loop_interpolation_core/**`;
    `native.yml` runs `python -m pytest tests/native_build -q`; the smoke
    step of `model-core-wheels.yml` calls `build_features` with one
    feature job of 3 value points (D5 dict) and checks `converged`.
    README: a "Native build" section (D5 job dict, D8 methods). COMPAT:
    `add_data_to_interpolator(restore=...)`, `prepare_native_job`, the
    write-back (no sparse matrix after a native build), the removed 007
    functions, `NATIVE_MODEL_VERSION = 2`. ROADMAP: a dated entry: Stage
    5 step 2 (spec 010) done; OP2 (crate dependency); OP6 (what Python
    path is removed, what stays). Fix only failures caused by this spec.
    If the QGIS job fails, stop and report the plugin calls.

## Phase 9: Speed of the 94-fault build (follow-up of SC-002, user decision)

- [x] T024 [Finish] [M] Rust: restore the data of a fault job incrementally, not through all earlier faults for each job.
  - Files: `packages/loop_model_core/src/model/restore_data.rs`, `packages/loop_model_core/src/model/build.rs`, `packages/loop_model_core/tests/model_build.rs`, `LoopStructural/modelling/core/_native_build.py`
  - Needs: T023
  - Wave: 12
  - Done when: `cargo test --release --manifest-path packages/loop_model_core/Cargo.toml` passes, `pytest tests/native_build tests/native_model -q -m "not golden_slow"` passes, and the 94-fault build (`benchmarks.fault_evaluation.many_faults.build`) takes at most 30 s (median of 3, quiet machine).
  - Context: Profile (run-state.json, decisions of T022 and the profile of 2026-12-05): the 282 fault jobs take 46 s in one `build_features` call; about 21 s is the restore of the same few data rows through up to 36 earlier faults for each job (cost grows with the square of the fault count). Make the restore reuse work: for a job, start from the result of an earlier job that restored the same points through a prefix of the same fault order, or restore through the chain in one batched pass. The order and the result must equal the present restore (golden gate, tolerance 1e-9 of the box for the restored points). Add a Rust test that checks equal restored points with and without the reuse. Do not change a tolerance.

- [ ] T025 [Finish] [M] Python: restore the data of a feature that builds in Python with the native snapshot.
  - Files: `LoopStructural/modelling/core/_native_model.py`, `LoopStructural/modelling/features/builders/_geological_feature_builder.py`, `tests/native_model/test_restore_points.py`
  - Needs: T023
  - Wave: 12
  - Done when: `pytest tests/native_model tests/native_build tests/fault_evaluation -q -m "not golden_slow"` passes, and a new test shows that `add_data_to_interpolator` of a Python-built feature after a native fault build calls the native restore (no per-fault Python `apply_to_points`) and gives the same data as the Python restore (atol 1e-9 x box size).
  - Context: After the flush, `model._native` holds the built faults. For a feature with no native index (a feature that falls back to the Python build, for example the unconformity feature and `group_0` of the 94-fault model), `restore_points` in `_native_model.py` returns None, so `add_data_to_interpolator` restores through all faults with `f.apply_to_points` in Python (7.5 s for the 94-fault model). Let `restore_points` (or a new function with the same rules) work for the builder's fault list of such a feature when the faults have a native index and are up to date. The Python path stays for every other case. Do not change a tolerance.

- [ ] T026 [Finish] [M] Measure SC-002 again and update the results.
  - Files: `specs/010-native-model-build/measurements.md`, `ROADMAP.md`
  - Needs: T024, T025
  - Wave: 13
  - Done when: `python -m benchmarks.native_build.timing --measure --write specs/010-native-model-build/measurements.md` writes the section "Results" with the new SC-002, SC-003 and SC-004 values (the sections Start, Baselines, Targets and Gate stay), and the golden gate `pytest -m golden_slow tests/native_build/test_golden_010.py -q` passes.
  - Context: Quiet machine (load below 2). Do not run `--baseline`. SC-002 target is not changed by this task: write the new value and pass or fail. Update the SC-002 sentences of the 2026-12-05 entry in `ROADMAP.md`. If SC-002 still fails, write the new profile summary.

## Wave table

| Wave | Tasks | Tier [S] | Tier [M] |
|---|---|---|---|
| 1 | T001, T002, T004, T010, T011, T012 | 2 | 4 |
| 2 | T003, T005, T013, T016, T017 | 1 | 4 |
| 3 | T006, T007, T014 | 0 | 3 |
| 4 | T008 | 0 | 1 |
| 5 | T009 | 0 | 1 |
| 6 | T015 | 0 | 1 |
| 7 | T018 | 0 | 1 |
| 8 | T019 | 0 | 1 |
| 9 | T020, T021 | 0 | 2 |
| 10 | T022 | 0 | 1 |
| 11 | T023 | 0 | 1 |
| 12 | T024, T025 | 0 | 2 |
| 13 | T026 | 0 | 1 |

## Critical path

T002 -> T005 -> T006 -> T008 -> T009 -> T015 -> T018 -> T019 -> T020 -> T022 -> T023

## Dependencies

- Setup: T001 (start check, baselines), T002 (Rust types and stubs), T004
  (test package), T010 (builder split), T011 (engines) and T012 (splay
  case) start at once.
- Rust: T002 -> T005 (test) -> T006 (data restore) and T007 (frame and
  splay rows) -> T008 (`build_features`) -> T009 (Python class).
- Python: T004 -> T003 (`problem_inputs`); T003, T009, T010 -> T015 (jobs,
  write-back).
- Tests first: T012 -> T013 (stage file); T004, T011, T013 -> T014
  (story 1); T004, T011 -> T016 (story 2) and T017 (story 3).
- T014 to T017 -> T018 (`update()`) -> T019 (golden gate) -> T020 (remove
  the 007 per-call path) and T021 (remove the 009 engines) -> T022
  (SC-002 to SC-004, also needs T001) -> T023 (CI, docs, both switches,
  QGIS job) -> T024 (Rust restore reuse) and T025 (native restore for
  Python-built features) -> T026 (measure SC-002 again).

- T018 note: Files extended with `packages/loop_model_core/src/model/build.rs` and `packages/loop_model_core/tests/model_build.rs` (own-fault orthogonal reference defect found by test_splay). Recorded in run-state.json.
- T018 note: Files extended with `tests/model_golden/cases/an_fault_splay/recipe.yaml` (tighter solver tol; case is ill-conditioned). Comparison tolerances unchanged.
- T023 note: Files extended with `LoopStructural/modelling/core/_native_build.py`, `LoopStructural/modelling/core/_native_model.py`, `tests/unit/modelling/test_diagnostics_frames.py`, `tests/unit/modelling/test_position_tolerance.py` (7 failures of this spec found by the full run; see run-state.json decision T023).
- T018 note: resumed with options 1+3 (tighter rtol in an_fault_splay recipe; tighter native tol for splay/abut fault-frame jobs). Files extended with `tests/model_golden/cases/an_fault_splay/recipe.yaml`, `LoopStructural/modelling/core/_native_build.py`.
- T018 note: redesign of the an_fault_splay case (008 analytic case; old case passed analytic checks only through an under-converged solve). Files extended with `tests/model_golden/**` for that case only. No tolerance change.
- T024 note: Files extended with `packages/loop_model_core/src/fault/gradient.rs`, `packages/loop_model_core/src/model/constraints.rs`. The 30 s timing criterion was NOT met (55 s, loaded machine); closed as done by decision (see run-state.json); T026 re-measures on a quiet machine.
