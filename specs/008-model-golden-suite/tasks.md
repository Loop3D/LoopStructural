# Tasks: Golden suite for model builds

**Input**: `specs/008-model-golden-suite/` (`spec.md`, `plan.md`)
**Prerequisites**: `plan.md` (required), `spec.md` (required for the user stories), spec 012 merged

<!-- Written in ASD-STE100 Simplified Technical English. -->

## Orchestrator notes

- Run this file with the spec-orchestrator skill. It has the rules for the
  worktree, the sub agents, the checks and the commits.
- Waves: 7. Tiers: [S] = simple model, [M] = standard model.
- Do not start a task with "Blocked by".
- Constitution rules for every task: numpy-style docstrings and type hints
  in new code; lint target py39 (`from __future__ import annotations`;
  dataclass fields use `typing.Optional`, `Dict`, `List`, `Tuple`); no
  change to library code under `LoopStructural/` or `packages/`; merge gate
  `pytest` and `ruff check LoopStructural packages`.
- Spec 012 must be merged first: the tasks use `GeologicalModel.load_recipe`,
  `to_recipe_dict`, `LoopStructural.modelling.core._recipe_io` and
  `tests/integration/recipe_examples.py`.
- T001 must finish before T002 changes the default `pytest` run (FR-010:
  measure the time before this spec).
- The open points OP1 to OP10 of `plan.md` have defaults. The tasks use the
  defaults. No task is blocked. If an analytic check (OP2) or the
  sensitivity test (OP10) fails on master, do not change a tolerance: stop
  and report.

## Phase 1: Setup

- [x] T001 [Setup] [M] Measure the duration of the default `pytest` run before this spec (FR-010).
  - Files: `specs/008-model-golden-suite/measurements.md`
  - Needs: none
  - Wave: 1
  - Done when: `measurements.md` has a section "Before spec 008" with the CI duration of the `pytest` step of the last successful `tester.yml` run on `master`, and the local wall time of `pytest -q`, each with the commit.
  - Context: CI value: `gh run list --workflow tester.yml --branch master --status success --limit 1 --json databaseId,headSha`,
    then `gh run view <id> --json jobs`; for each job, the `pytest` step
    duration = `completedAt - startedAt`. Record each job (os, python) and
    the run URL. If `gh` cannot reach GitHub, write "CI value not available"
    and the reason. Local value: run `pytest -q` once at the present commit
    (no change in the tree); record the summary line, the wall time, the
    CPU (`/proc/cpuinfo` model name), the OS and `git rev-parse HEAD`.
    Measure only; change no code. ASD-STE100 text.

- [x] T002 [Setup] [S] Add the `golden_slow` and `example_gallery` markers and deselect them by default (FR-010, OP6).
  - Files: `pyproject.toml`, `tests/integration/test_recipe_examples.py`
  - Needs: T001
  - Wave: 2
  - Done when: `pytest --markers | grep -E "golden_slow|example_gallery"` shows both, and `pytest tests/integration/test_recipe_examples.py -q` reports all tests deselected.
  - Context: In `[tool.pytest.ini_options]` of `pyproject.toml` set
    `addopts = "--import-mode=importlib -m \"not golden_slow and not example_gallery\""`
    and add
    `markers = ["golden_slow: large build cases of spec 008; run in the separate CI job", "example_gallery: runs every example script; run in the example CI job"]`.
    Keep `testpaths` and `pythonpath`. In
    `tests/integration/test_recipe_examples.py` (spec 012, OP7) add
    `pytestmark = pytest.mark.golden_slow` at module level (import `pytest`
    if it is not imported). Change nothing else.

- [x] T003 [Setup] [M] Add the stubs of the `tests/model_golden` package.
  - Files: `tests/model_golden/__init__.py`, `tests/model_golden/cases.py`, `tests/model_golden/engines.py`, `tests/model_golden/measures.py`, `tests/model_golden/compare.py`, `tests/model_golden/analytic.py`, `tests/model_golden/regenerate.py`, `tests/model_golden/reference_reason.py`
  - Needs: none
  - Wave: 1
  - Done when: `python -c "import tests.model_golden.cases, tests.model_golden.engines, tests.model_golden.measures, tests.model_golden.compare, tests.model_golden.analytic, tests.model_golden.regenerate, tests.model_golden.reference_reason"` exits 0 and `pytest tests/model_golden -q` collects with no error.
  - Context: Use the exact names and signatures of `plan.md` D2 to D9
    (also listed in "Handover"). Real constants now: `CASES_DIR`,
    `STAGES_DIR`, `TAGS`, `REFERENCE_ENGINE = "reference"`, `GRID_CELLS`,
    `VALUE_CELLS`, `DISPLACEMENT_CELLS`, `MAX_SURFACE_VERTICES`, `TIERS`
    (D4 values), `BOX_ORIGIN`, `BOX_MAXIMUM`, `REPORT_SCHEMA`,
    `REPORT_VERSION`, `REASON_PREFIX`, `REFERENCE_DIR`. Real dataclasses:
    `BuildCase` (with `directory` and `recipe_path`), `StageList`, `Engine`,
    `Record`, `TierTolerances`, `CaseResult` (fields only), `Report`
    (fields only), `AnalyticCheck`; real `class NotSupported(Exception)`.
    `EXAMPLE_CASES = {}`, `ANALYTIC_CASES = {}`, `ENGINES = {}`,
    `MODELS = {}`. Every function and method body raises
    `NotImplementedError`. `compare.py` and `regenerate.py` end with
    `if __name__ == "__main__": sys.exit(main())`. Import heavy modules
    (skimage, `tests.integration.recipe_examples`) inside functions.

## Phase 2: Foundation (story 3 core)

- [x] T004 [P] [US3] [M] Test: grid, capture, surface distance, boundary rule and tiers (FR-003, FR-004).
  - Files: `tests/model_golden/test_measures.py`
  - Needs: T003
  - Wave: 2
  - Done when: `pytest tests/model_golden/test_measures.py -q` fails with the stubs of T003, then passes after T005.
  - Context: Use a small model made in the test: box `[0,0,0]` to
    `[1000,1000,500]`, foliation `strati` with `val = z` data (25 points on
    `z = 100, 200, 300`, normals `(0,0,1)`), built with `update()`. Tests:
    (1) `cell_centres(model, (2, 2, 2))` equals the 8 centres in `ij` order
    (`x` slowest). (2) `capture(model)` gives `ids.shape == (100, 100, 50)`,
    levels of `strati` from its column or the quantiles, surfaces with
    <= 2000 vertices, each vertex near its level. (3) Shift: a second model
    with `val = z - 5` data: `compare_results` in `re-solve` gives a
    `surface_distance` record near 5 and status `fail` (tolerance 1.0).
    (4) Same model twice in `same-field`: all records `pass`. (5) OP5: an id
    difference in a cell next to a different id is excused in same-field; an
    interior one is not. (6) `CaseResult.save` then `load` gives equal arrays.
    (7) `TIERS["re-solve"].orientation_floor_deg == pytest.approx(0.0573, abs=1e-4)`.

- [x] T005 [US3] [M] Implement `measures.py` (FR-003, FR-004, OP3, OP4, OP5, OP7).
  - Files: `tests/model_golden/measures.py`
  - Needs: T004
  - Wave: 3
  - Done when: `pytest tests/model_golden/test_measures.py -q` passes.
  - Context: Follow `plan.md` D4 exactly: `cell_centres`, `measured_features`
    (skip `FeatureType.UNCONFORMITY` and `ONLAPUNCONFORMITY`; a
    `StructuralFrame` gives `"<name>__0..2"`), `surface_levels`, `capture`
    (marching cubes with `skimage.measure.marching_cubes`, NaN fill, vertex
    filter `|f - level| / |grad f| <= 0.5 * min(step)`, at most 2000 vertices
    with `default_rng(0)`), misfit (value: RMS distance; orientation: mean
    angle in degrees; skip tangent `VectorPoints`), displacement with
    `fault.evaluate_displacement` at `DISPLACEMENT_CELLS`, `CaseResult.save`
    and `load` (npz keys of D4, `allow_pickle=False`), and `compare_results`
    with the measure table of D4. Boundary rule (OP5): a cell is excused if
    one of its 6 neighbours in grid A has a different id (or NaN state).
    `value` and `gradient` records only when `model_a` is not `None`.

- [x] T006 [P] [US3] [M] Test: case list, tags, stage files and engines (FR-001, FR-011).
  - Files: `tests/model_golden/test_cases.py`, `tests/model_golden/test_engines.py`
  - Needs: T003
  - Wave: 2
  - Done when: `pytest tests/model_golden/test_cases.py tests/model_golden/test_engines.py -q` fails with the stubs, then passes after T007.
  - Context: `test_cases.py`: (1) the FR-001 list (`examples/1_basic`
    plot_2, plot_4, plot_5, plot_6, plot_7; `examples/2_fold` all three;
    `examples/3_fault` all four; `examples/4_advanced` plot_1, plot_3) is
    equal to the set of `source` of `EXAMPLE_CASES`; (2) the 6 analytic ids
    of D5 are in `ANALYTIC_CASES`; (3) `case_tags` on recipes written to
    `tmp_path` (one fault with a splay, one P2Fold, one region, one data
    row with `l` and `u`); (4) a stage file in `tmp_path` (monkeypatch
    `STAGES_DIR`) with an unknown tag or case raises `ValueError`; (5) for
    each real file in `STAGES_DIR`, `cases == cases_without_tags(exclude_tags)`
    when `exclude_tags` is not empty. Tests (3) to (5) do not need case
    files. `test_engines.py`: `python`, `python-cg`, `python-native-solver`
    exist; `register_engine` of an existing name or `"reference"` raises
    `ValueError`; `get_engine("x")` raises `KeyError` with the names; the
    `python-cg` build of a recipe in `tmp_path` writes `recipe.python-cg.yaml`
    with `solver: cg` in every feature `settings`; `solved_fields=True`
    without a fields file raises `FileNotFoundError`.

- [x] T007 [US3] [M] Implement `cases.py` and `engines.py`, with the example case list.
  - Files: `tests/model_golden/cases.py`, `tests/model_golden/engines.py`
  - Needs: T006
  - Wave: 3
  - Done when: `pytest tests/model_golden/test_cases.py tests/model_golden/test_engines.py -q` passes.
  - Context: `plan.md` D2, D3 and D8. Read `tests/integration/recipe_examples.py`
    (spec 012): add one `EXAMPLE_CASES` entry `"ex_<function>"` for each
    model function, with `source` = its example path and `slow=True`.
    `ANALYTIC_CASES`: `an_flat_layers`, `an_dipping_plane`, `an_fault_throw`,
    `an_fault_tip`, `an_erosional_unconformity`, `an_fold`, `source="analytic"`,
    `function` = the name without `an_`, `slow=False`. Tags exactly as D2.
    `load_stage` reads YAML with
    `parse_recipe_text(text, json_format=False)`; closed keys `stage`,
    `exclude_tags`, `cases`. Engines: `recipe_engine(name, solver)` as D3;
    register `python` (None), `python-cg` ("cg"), `python-native-solver`
    ("native").

- [x] T008 [P] [US3] [M] Test: comparison, report schema, not supported and required cases (FR-006, FR-007, FR-011, story 1 scenario 2).
  - Files: `tests/model_golden/test_compare.py`
  - Needs: T003
  - Wave: 2
  - Done when: `pytest tests/model_golden/test_compare.py -q` fails with the stubs, then passes after T009.
  - Context: Monkeypatch `cases.all_cases` and `CASES_DIR` to one small case
    written in `tmp_path` (the flat-layer model of `test_measures.py`, saved
    with `save_recipe(..., data_reference="data.csv")` and
    `model.data.to_csv`). Register test engines with `register_engine` and
    remove them after (monkeypatch `engines.ENGINES` with a copy). Tests:
    (1) `compare_engines("python", "python", tier="re-solve")`: `passed`,
    `to_dict()` has the keys of D6 and each record the 11 keys. (2) An
    engine that raises `NotSupported("no")`: one `build` record
    `not_supported` with reason `"<engine>: no"`; report `passed` is True.
    (3) The same with the case required (stage file in `tmp_path`): `passed`
    is False. (4) An engine that shifts `val` by 5: the report fails, and
    `summary()` names the case, `surface_distance`, the feature and a
    difference near 5. (5) `same-field` with `engine_a="reference"` raises
    `ValueError`. (6) `main([...])` returns 0 or 1 and writes the report.

- [ ] T009 [US3] [M] Implement `compare.py` (FR-006, FR-007, FR-011).
  - Files: `tests/model_golden/compare.py`
  - Needs: T005, T007, T008
  - Wave: 4
  - Done when: `pytest tests/model_golden/test_compare.py -q` passes.
  - Context: `plan.md` D6: `Report` (`passed`, `failures`, `summary`,
    `to_dict` with `schema`, `version`, `counts`, `records`; `write` with
    `allow_nan=False`, NaN and inf as `null`), `compare_case` steps 1 to 7
    (same-field: solve once with `python`, `save_solved_fields(m,
    solved_fields_path(copy), read_recipe_file(copy))`, a `RecipeError`
    gives a `not_supported` case; exceptions `NotSupported`,
    `NotImplementedError`, `ImportError` (also as `__cause__`) give
    `not_supported`, others `error`; the run goes on), `compare_engines`
    (stage -> `required`), and the CLI flags of D6. Analytic cases add
    `analytic` records from `analytic.check`.

## Phase 3: Story 2, analytic cases

- [x] T010 [P] [US2] [M] Test: the 6 analytic cases pass their checks (FR-005, SC-002).
  - Files: `tests/model_golden/test_analytic.py`
  - Needs: T003
  - Wave: 2
  - Done when: `pytest tests/model_golden/test_analytic.py -q` fails with the stubs, then the check tests pass after T011 and the reference tests pass after T014.
  - Context: Parametrise over `flat_layers`, `dipping_plane`, `fault_throw`,
    `fault_tip`, `erosional_unconformity`, `fold`. Test A:
    `m = analytic.make_model(name); m.update()`; every
    `AnalyticCheck` of `analytic.check(name, m)` has `error <= tolerance`;
    the message lists name, error and tolerance. Test B:
    `compare_engines("reference", "python", tier="re-solve", cases=["an_" + name]).passed`,
    with `report.summary()` as the message. Test C: `horizon_depth` on a
    model with `val = z` data gives `v` within 1.0 for `v = 100`.
    Tolerances (OP2, box size 1000): depth 1.0; dip and dip direction 0.5
    degrees; throw 1.0; tip offset 1.0; unconformity cut 0; fold depth 5.0.

- [!] T011 [US2] [M] Implement `analytic.py`: 6 analytic models and their checks (FR-005, OP1, OP2).
  - Blocked: an_fault_throw (tol 1.0, errors 0.66-1.99) and an_fold (tol 5.0, outer horizons 22.8) fail OP2 on this code; tolerance not changed. Maintainer decision needed.
  - Files: `tests/model_golden/analytic.py`
  - Needs: T010
  - Wave: 3
  - Done when: `pytest tests/model_golden/test_analytic.py -q -k "not reference"` passes (test A and test C).
  - Context: Follow the table of `plan.md` D5 exactly (box `[0,0,0]` to
    `[1000,1000,500]`, data, settings, checks, tolerances). The fault
    profile is `FaultDisplacement(gx=Composite(Ones(), Zeros()), gy=Ones(),
    gz=Ones() or smooth_peak, scale=1.0)` from
    `LoopStructural.modelling.features.fault._fault_function`. The truth is
    the generating geometry: a normal fault moves the hanging wall down;
    if the model moves it up, fix the slip vector or the sign in the data
    generator, not the check. `an_fold` is the C-003 fallback (OP1):
    `z = z0 + 50 sin(2 pi x / 500)`, axis `(0, 1, 0)`. No random numbers.
    If a check fails on master with the OP2 tolerance, stop and report the
    error value; do not change the tolerance.

## Phase 4: Story 1, references and example cases

- [x] T012 [P] [US1] [M] Test: the regenerate command and the reason check (FR-009, FR-012, SC-006).
  - Files: `tests/model_golden/test_regenerate.py`, `tests/model_golden/test_reference_reason.py`
  - Needs: T003
  - Wave: 2
  - Done when: `pytest tests/model_golden/test_regenerate.py tests/model_golden/test_reference_reason.py -q` fails with the stubs, then passes after T013.
  - Context: `test_regenerate.py`: (1) `main(["--write"])` without
    `--reason` raises `SystemExit` with code 2. (2) With `CASES_DIR`
    monkeypatched to `tmp_path`, `write_case(get_case("an_flat_layers"),
    "test")` writes `recipe.yaml`, `data.csv`, `reference.npz`,
    `reference.json`; `validate_case` returns `[]`; `reference.json` has
    `reason == "test"`, the keys of D7, `provenance.commit`, `os`,
    `threads`, `computer.cpu`, and no host name (`platform.node()` not in
    the text). (3) Change one byte of `data.csv`: `validate_case` returns a
    problem. `test_reference_reason.py`: `has_reason` is True for
    `"x\nGolden-reference-reason: new solver\n"`, False for `""`, for
    `"Golden-reference-reason:   "` and for the prefix inside a line;
    `main` with `changed_reference_files` monkeypatched to one file and
    env `PR_BODY=""` returns 1; with no changed file returns 0.

- [ ] T013 [US1] [M] Implement `regenerate.py`, `reference_reason.py` and the suite README (FR-009, FR-012, SC-006, OP8, OP9).
  - Files: `tests/model_golden/regenerate.py`, `tests/model_golden/reference_reason.py`, `tests/model_golden/README.md`
  - Needs: T005, T007, T012
  - Wave: 4
  - Done when: `pytest tests/model_golden/test_regenerate.py tests/model_golden/test_reference_reason.py -q` passes.
  - Context: `plan.md` D7 and D9. `write_case`: example model from
    `tests.integration.recipe_examples` (import as spec 012's
    `test_recipe_examples.py` does) or `analytic.make_model`; write
    `data.csv` (`to_csv(index=False)`) and `recipe.yaml`
    (`write_recipe_file(model.to_recipe_dict(data_reference="data.csv"), p)`);
    build the written file with the `python` engine; `capture(...).save`;
    `reference.json` as D7 (`json.dumps(..., indent=2, sort_keys=True) + "\n"`).
    Pattern: `tests/fault_evaluation/regenerate.py` (validate by default,
    write only with `--write`). `reference_reason.changed_reference_files`
    runs `git diff --name-only <base>...HEAD -- tests/model_golden/cases/`.
    README (ASD-STE100): how to run the suite, the slow marker, the
    compare CLI, the regenerate command, and the PR line
    `Golden-reference-reason: <text>`.

- [ ] T014 [US1] [M] Write the build cases and their references.
  - Files: `tests/model_golden/cases/`
  - Needs: T007, T011, T013
  - Wave: 5
  - Done when: `python -m tests.model_golden.regenerate` exits 0 and `ls tests/model_golden/cases` lists every id of `all_cases()`.
  - Context: Run `python -m tests.model_golden.regenerate --write --reason "initial references (spec 008)"`
    once at a clean tree (commit first if necessary so that `dirty` is
    false), with no thread variables set. Do not edit generated files by
    hand. If a case fails to write, report the case and the error; do not
    remove it from the case list. Report the total size of
    `tests/model_golden/cases/` (`du -sh`); if it is above 50 MB, report it
    and continue.

- [ ] T015 [US1] [M] Test: every example case passes against its reference, and fails with regularisation x 10 (SC-001, SC-004, OP10).
  - Files: `tests/model_golden/test_example_cases.py`, `tests/model_golden/test_regularisation_sensitivity.py`
  - Needs: T009, T014
  - Wave: 6
  - Done when: `pytest -m golden_slow tests/model_golden/test_example_cases.py tests/model_golden/test_regularisation_sensitivity.py -q` passes.
  - Context: Both modules have `pytestmark = pytest.mark.golden_slow` and
    are parametrised over the ids of `EXAMPLE_CASES`.
    `test_example_cases.py`: `compare_engines("reference", "python",
    tier="re-solve", cases=[id]).passed`, message `report.summary()`.
    `test_regularisation_sensitivity.py`: register (in the test) an engine
    that copies the recipe, multiplies `settings.regularisation` of every
    feature entry by 10 (absent: set `10.0`; a list: each item), and builds
    it; `compare_engines("reference", that engine, tier="re-solve",
    cases=[id]).passed` must be False. If a case still passes (OP10), do not
    skip it: stop and report the case and its records.

## Phase 5: Story 4, examples in CI

- [x] T016 [US4] [S] Test: run every example without a display (FR-008, SC-005).
  - Files: `tests/examples/__init__.py`, `tests/examples/test_example_gallery.py`
  - Needs: T002
  - Wave: 3
  - Done when: `pytest tests/examples -q` passes (the failure test runs; the gallery tests are deselected), and `pytest -m example_gallery tests/examples --collect-only -q` lists one test for each `examples/*/plot_*.py`.
  - Context: `__init__.py` is empty. In `test_example_gallery.py`:
    `REPO = Path(__file__).resolve().parents[2]`;
    `EXAMPLES = sorted((REPO / "examples").glob("*/plot_*.py"))`;
    `def run_example(path: Path, cwd: Path, timeout: float = 3600.0) -> subprocess.CompletedProcess`
    runs `[sys.executable, str(path)]` with `cwd=cwd`,
    `env={**os.environ, "MPLBACKEND": "Agg", "PYVISTA_OFF_SCREEN": "true"}`,
    `capture_output=True`, `text=True`, `timeout=timeout`.
    `test_example(path, tmp_path)`: marker `pytest.mark.example_gallery`,
    parametrised over `EXAMPLES` with `ids=[str(p.relative_to(REPO / "examples")) ...]`;
    assert `returncode == 0` with the last 50 lines of stderr in the message.
    `test_run_example_reports_failure(tmp_path)` (not marked): write
    `bad.py` with `raise SystemExit(3)`; `run_example(...).returncode == 3`.
    Numpy docstrings and type hints.

- [ ] T017 [US4] [M] Add the CI workflow for the gallery, the slow cases and the reason check (FR-008, FR-010, SC-005, SC-006).
  - Files: `.github/workflows/model-golden.yml`
  - Needs: T013, T016
  - Wave: 5
  - Done when: `python -c "import yaml,sys; d=yaml.safe_load(open('.github/workflows/model-golden.yml')); assert set(d['jobs'])=={'example-gallery','golden-slow','reference-reason'}"` exits 0.
  - Context: `plan.md` D10. Triggers: `pull_request` and `push` to
    `master`, `workflow_dispatch`; `permissions: contents: read`; no paths
    filter. `example-gallery`: copy the Python, apt (`libosmesa6-dev
    libgl1-mesa-dev`), `pip install -e .[docs]` and `vtk-osmesa==9.3.0`
    steps of `.github/workflows/documentation.yml`; env
    `PYVISTA_OFF_SCREEN: "true"`, `MPLBACKEND: Agg`; run
    `pytest -m example_gallery tests/examples -v`. `golden-slow`: copy the
    install steps of `.github/workflows/tester.yml` (one OS, one Python);
    run `pytest -m golden_slow tests/model_golden tests/integration -v`.
    `reference-reason`: `if: github.event_name == 'pull_request'`;
    `actions/checkout@v4` with `fetch-depth: 0`; `actions/setup-python@v5`;
    env `PR_BODY: ${{ github.event.pull_request.body }}`; run
    `python -m tests.model_golden.reference_reason --base origin/${{ github.base_ref }}`.
    Never put the body in the shell text. Do not change other workflows.

## Phase 6: Story 3 evidence

- [ ] T018 [US3] [M] Run the scipy `cg` and `solver="native"` comparison on all cases (SC-003).
  - Files: `specs/008-model-golden-suite/measurements.md`
  - Needs: T001, T009, T014
  - Wave: 6
  - Done when: `measurements.md` has a section "SC-003" with the command, the commit, the counts by status, and either "passed" or the list of failed records.
  - Context: Build the native core as `.github/workflows/native.yml` does
    (`maturin develop --release -m packages/loop_interpolation_core/Cargo.toml`
    in the active environment). Run
    `python -m tests.model_golden.compare --engine-a python-cg --engine-b python-native-solver --tier re-solve --report /tmp/sc003.json`.
    SC-003 passes if every record that is not `not_supported` passes.
    Record the `not_supported` cases with their reasons. Do not commit the
    report JSON. If a supported case fails, report it; do not change a
    tolerance. Do not change T001's section.

## Phase 7: Finish

- [ ] T019 [Finish] [M] Record the decisions, measure the time after, and run the merge gates.
  - Files: `ROADMAP.md`, `specs/008-model-golden-suite/measurements.md`, `tests/model_golden/`, `tests/examples/`
  - Needs: T001, T002, T003, T004, T005, T006, T007, T008, T009, T010, T011, T012, T013, T014, T015, T016, T017, T018
  - Wave: 7
  - Done when: `ruff check LoopStructural packages && pytest` passes, and `measurements.md` has a section "After spec 008" with the local wall time of `pytest -q` and its difference from the "Before" value (FR-010: at most 5 minutes).
  - Context: `ROADMAP.md`: add a dated decision entry for spec 008
    (ASD-STE100): build cases are recipes of spec 012 in
    `tests/model_golden/cases/`; the report of
    `python -m tests.model_golden.compare` (same-field and re-solve tiers)
    is the acceptance gate of stages 009 to 011; each stage lists its
    required cases in `tests/model_golden/stages/<stage>.yaml`; the example
    gallery runs in CI on each pull request (`model-golden.yml`); references
    change only with `regenerate --write --reason` and a
    `Golden-reference-reason:` line. Measure `pytest -q` on the same
    computer as T001. Say that the CI value is checked on the pull request.
    Fix only failures caused by this spec. Do not change references or
    tolerances.

## Wave table

| Wave | Tasks | Tier [S] | Tier [M] |
|---|---|---|---|
| 1 | T001, T003 | 0 | 2 |
| 2 | T002, T004, T006, T008, T010, T012 | 1 | 5 |
| 3 | T005, T007, T011, T016 | 1 | 3 |
| 4 | T009, T013 | 0 | 2 |
| 5 | T014, T017 | 0 | 2 |
| 6 | T015, T018 | 0 | 2 |
| 7 | T019 | 0 | 1 |

## Critical path

T003 -> T004 -> T005 -> T013 -> T014 -> T015 -> T019

## Dependencies

- Setup: T001 (time before) and T003 (stubs) start at once. T002 (markers)
  waits for T001.
- Foundation: each test task of wave 2 needs only the stubs. Each
  implementation needs its test: T004 -> T005 (measures), T006 -> T007
  (cases, engines), T008 -> T009 (compare, also needs T005 and T007).
- Story 2: T010 -> T011 (analytic models).
- Story 1: T012 -> T013 (regenerate, reason) -> T014 (write the cases) ->
  T015 (example and sensitivity tests).
- Story 4: T002 -> T016 (gallery test) -> T017 (workflow, also needs T013).
- T018 (SC-003) needs the cases and the comparison. T019 needs all.
