# Tasks: Complete model recipe

**Input**: `specs/012-complete-model-recipe/` (`spec.md`, `plan.md`)
**Prerequisites**: `plan.md` (required), `spec.md` (required for the user stories)

<!-- Written in ASD-STE100 Simplified Technical English. -->

## Orchestrator notes

- Run this file with the spec-orchestrator skill. It has the rules for the
  worktree, the sub agents, the checks and the commits.
- Waves: 8. Tiers: [S] = simple model, [M] = standard model.
- Do not start a task with "Blocked by".
- Constitution rules for every task: numpy-style docstrings and type hints
  in new code; lint target py39 (pydantic fields use `typing.Optional`,
  `Union`, `List`, `Dict`, not `X | None`); no change to a stable
  `GeologicalModel` signature; merge gate `pytest` and
  `ruff check LoopStructural packages`.
- T001 must finish before any task changes `_model_serializer.py`
  (FR-012: store the version 1 files with the present code).
- The open points OP1 to OP7 of `plan.md` have defaults. The tasks use the
  defaults. No task is blocked.

## Phase 1: Setup

- [x] T001 [P] [Setup] [M] Store the version 1 recipes of the present tests as files (FR-012).
  - Files: `tests/unit/modelling/data/recipe_v1/`
  - Needs: none
  - Wave: 1
  - Done when: each file in `tests/unit/modelling/data/recipe_v1/` loads
    with the present code: `python -c "import json,glob;from LoopStructural import GeologicalModel as G;[G.from_recipe_dict(json.load(open(p))) for p in glob.glob('tests/unit/modelling/data/recipe_v1/*.json') if 'reference' not in p]"`
    exits 0, and `reference.json` loads when the current folder is the data folder.
  - Context: Use the PRESENT code (`GeologicalModel.to_recipe_json`) to write
    the files. Do not change code. Copy the model set-up of the present tests in
    `tests/unit/modelling/test_geological_model.py`:
    `inline.json` = `test_model_recipe_roundtrip_inline_data` (claudius first 3
    rows, unit `strati` thickness 1.0);
    `reference.json` + `reference.csv` = `test_model_recipe_roundtrip_data_reference`,
    with the data path written as the relative text `reference.csv`;
    `features_and_faults.json` = `test_model_recipe_roundtrip_state_includes_features_and_faults`;
    `fault.json` = a model with `create_and_add_fault("fault_0", 40.0)` and
    `create_and_add_foliation("group_0")` (data of `tests/fault_evaluation/models.py`
    `_rows(1, 0)`, box origin `[0,0,-1000]`, maximum `[1000,1000,0]`), so one
    entry has `kind: "fault"`. Write with `indent=2`.

- [x] T002 [P] [Setup] [M] Add the YAML 1.2 and schema dependencies.
  - Files: `pyproject.toml`, `conda/meta.yaml`, `requirements.txt`
  - Needs: none
  - Wave: 1
  - Done when: `pip install -e . && python -c "import ruamel.yaml, pydantic; assert pydantic.VERSION >= '2'"` exits 0.
  - Context: Add `"ruamel.yaml>=0.18"` and `"pydantic>=2"` to
    `[project] dependencies` in `pyproject.toml`. Add
    `"modelling/core/recipe_v2.schema.json"` to
    `[tool.setuptools.package-data] LoopStructural`. Add
    `- ruamel.yaml >=0.18` and `- pydantic >=2` under `requirements: run` in
    `conda/meta.yaml`. Add the lines `ruamel.yaml>=0.18` and `pydantic>=2` to
    `requirements.txt`. Reason (comment in no file): ruamel.yaml reads YAML 1.2,
    so `1e-08` is a float.

## Phase 2: Foundation

- [x] T003 [Found] [M] Add the stubs of the four recipe modules.
  - Files: `LoopStructural/modelling/core/_recipe_schema.py`, `LoopStructural/modelling/core/_recipe_io.py`, `LoopStructural/modelling/core/_recipe_loader.py`, `LoopStructural/modelling/core/_recipe_writer.py`
  - Needs: T002
  - Wave: 2
  - Done when: `python -c "from LoopStructural.modelling.core import _recipe_schema, _recipe_io, _recipe_loader, _recipe_writer"` exits 0 and `ruff check LoopStructural packages` passes.
  - Context: Use the exact signatures of `plan.md` D5, D6, D8 and D9
    ("Handover" lists all of them). `_recipe_schema.py` has the real
    `RECIPE_SCHEMA_NAME = "LoopStructural.GeologicalModelRecipe"`,
    `RECIPE_VERSION = 2` and `class RecipeError(ValueError)`, and an empty
    `class RecipeV2(pydantic.BaseModel)` with
    `model_config = ConfigDict(extra="forbid")`. Every function body raises
    `NotImplementedError`. Import `GeologicalModel` only under
    `TYPE_CHECKING` (circular import). Numpy docstrings and type hints.

- [x] T004 [P] [US2] [M] Test: schema validation, error places and the published file (FR-009, FR-010, SC-006).
  - Files: `tests/unit/modelling/test_recipe_schema.py`
  - Needs: T003
  - Wave: 3
  - Done when: `pytest tests/unit/modelling/test_recipe_schema.py -q` fails with the stubs of T003, then passes after T005.
  - Context: Tests: (1) a minimal valid version 2 dict (box, empty column,
    one `foliation` with `settings: {nelements: 1000, regularisation: 1}`)
    validates; the int `1` stays an int. (2) An unknown key
    `regularisaton` in `settings` raises `RecipeError` whose text contains
    `model.features[0] (strati).settings.regularisaton: unknown key`.
    (3) A missing `displacement` of a `fault` entry gives `missing key` and
    its place. (4) `json.loads(Path(LoopStructural.modelling.core.__file__).parent.joinpath("recipe_v2.schema.json").read_text()) == recipe_json_schema()`.
    (5) The schema has `additionalProperties: false` for the settings
    definitions. (6) `fold` and `frame` together on one foliation fail.
    Use the YAML shape of `plan.md` D2 to D4.

- [x] T005 [US2] [M] Write the pydantic schema and generate `recipe_v2.schema.json`.
  - Files: `LoopStructural/modelling/core/_recipe_schema.py`, `LoopStructural/modelling/core/recipe_v2.schema.json`
  - Needs: T004
  - Wave: 4
  - Done when: `pytest tests/unit/modelling/test_recipe_schema.py -q` passes.
  - Context: Implement every class and key of `plan.md` D2, D3, D4 and D5
    (the class list is in D5). `Number = Union[StrictInt, StrictFloat]`.
    Discriminated unions on `kind` (features), `type` (profiles and profile
    functions), and a union for column elements. All models
    `extra="forbid"`. `validate_recipe` converts `ValidationError` with
    `format_validation_error` (D5 rules: `[i]` for ints, drop the
    discriminator tag item, add `(name)` after `features[i]`,
    `extra_forbidden` -> `unknown key`, `missing` -> `missing key`).
    Generate the JSON file with
    `json.dumps(recipe_json_schema(), indent=2, sort_keys=True) + "\n"`.

- [x] T006 [P] [US1] [S] Test: YAML 1.2 floats and the recipe readers and writers (SC-007, FR-014).
  - Files: `tests/unit/modelling/test_recipe_io.py`
  - Needs: T003
  - Wave: 3
  - Done when: `pytest tests/unit/modelling/test_recipe_io.py -q` fails with the stubs of T003, then passes after T007.
  - Context: Functions in `LoopStructural.modelling.core._recipe_io`:
    `dump_recipe_yaml(recipe: dict) -> str`,
    `parse_recipe_text(text: str, *, json_format: bool) -> dict`,
    `read_recipe_file(path) -> dict`, `write_recipe_file(recipe: dict, path) -> None`,
    `recipe_digest(recipe: dict) -> str`, `solved_fields_path(p) -> Path`.
    Tests: 1000 floats from `numpy.random.default_rng(12)` (uniform,
    log-uniform 1e-300 to 1e300, both signs) plus `1e-08`, `0.0`, `-0.0`,
    `5e-324`, `inf`, `-inf` in `{"v": [...]}` round trip bit for bit
    (`struct.pack("<d", x)`); NaN reads as NaN. The text `v: 1e-08` reads as
    a float. `v: no` reads as the string `"no"`. A `.json` path:
    `write_recipe_file` warns `DeprecationWarning` and `read_recipe_file`
    reads it. A missing file raises `FileNotFoundError` with the path.
    `solved_fields_path("a/m.yaml") == Path("a/m.fields.npz")`.
    The digest does not change with key order.

- [x] T007 [US1] [M] Implement the YAML reader and writer of `_recipe_io.py`.
  - Files: `LoopStructural/modelling/core/_recipe_io.py`
  - Needs: T006
  - Wave: 4
  - Done when: `pytest tests/unit/modelling/test_recipe_io.py -q` passes.
  - Context: `ruamel.yaml.YAML(typ="safe", pure=True)`. Writer:
    `default_flow_style=None`; float representer writes `repr(x)`, adds
    `.0` when the text has no `.`, `e` or `n`, writes `.nan`, `.inf`,
    `-.inf`. Keep dict key order. `parse_recipe_text`: JSON with
    `json.loads`, else YAML; a result that is not a dict raises `RecipeError`.
    `read_recipe_file`: `.json` suffix -> JSON reader, other suffixes ->
    YAML. `write_recipe_file`: `.json` -> `DeprecationWarning` and
    `json.dumps(recipe, indent=2)`; else `dump_recipe_yaml`.
    `recipe_digest`: SHA-256 hex of `json.dumps(recipe, sort_keys=True,
    separators=(",", ":"), allow_nan=True)`. `solved_fields_path(p)`:
    `p.parent / (p.stem + ".fields.npz")`. Leave `save_solved_fields` and
    `load_solved_fields` as stubs (T017).

- [x] T008 [P] [US1] [M] Test: hooks that record creation arguments and switch off order-based relations.
  - Files: `tests/unit/modelling/test_recipe_hooks.py`
  - Needs: none
  - Wave: 1
  - Done when: `pytest tests/unit/modelling/test_recipe_hooks.py -q` fails, then passes after T009.
  - Context: Use the data of `tests/fault_evaluation/models.py` `_rows`.
    Tests: (1) `create_and_add_foliation("group_0", nelements=500, cpw=2.0)`
    -> `model["group_0"]._recipe_parameters == {"type": "foliation", "params": {...}}`
    with `params["cpw"] == 2.0`. (2) a domain fault: the model feature has
    `_recipe_parameters["type"] == "domain_fault"`. (3)
    `add_fold_to_feature` sets `_recipe_source["op"] == "fold"`;
    `convert_feature_to_structural_frame` sets `"frame"`. (4) In
    `FeatureRelationshipManager.explicit_relations(model)`, a foliation
    added after `add_unconformity` has no region, and
    `model._explicit_relations` is `False` again after the block.
    (5) `build_fold_frame(..., faults=[])` adds no fault. (6)
    `fault.builder.fault_minor_axis = 6.0` appends `{"fault_minor_axis": 6.0}`
    to `fault.builder.geometry_updates`; the creation adds nothing.
    (7) `limb_calculate_wavelength=False` reaches `fit` params
    (patch `BaseFoldRotationAngleProfile.fit`).

- [x] T009 [US1] [M] Implement the hooks in the model, factory, relations and builders.
  - Files: `LoopStructural/modelling/core/geological_model.py`, `LoopStructural/modelling/core/_model_feature_factory.py`, `LoopStructural/modelling/core/_model_relationships.py`, `LoopStructural/modelling/features/builders/_fault_builder.py`, `LoopStructural/modelling/features/builders/_folded_feature_builder.py`
  - Needs: T008
  - Wave: 2
  - Done when: `pytest tests/unit/modelling/test_recipe_hooks.py tests/unit/test_public_api_contract.py tests/fault_evaluation/test_golden.py -q` passes.
  - Context: Implement `plan.md` D7 exactly. `create_and_add_feature`
    records `_recipe_parameters` on `self.features[self.feature_name_index[name]]`.
    `add_fold_to_feature` / `convert_feature_to_structural_frame` record
    `_recipe_source`. `self._explicit_relations = False` in `__init__`;
    read it with `getattr(model, "_explicit_relations", False)`.
    `FeatureRelationshipManager.explicit_relations(model)` is a
    `contextlib.contextmanager` staticmethod. It switches off
    `add_domain_fault_above`, `add_unconformity_above`,
    `add_unconformities_above_fault`, `add_domain_fault_below`. New keyword
    `faults=None` for `build_fold_frame`, `build_folded_foliation`,
    `build_folded_fold_frame`, `build_domain_fault`. `FaultBuilder.geometry_updates`
    list, appended in each geometry setter only when not `_suspend_rebuild`.
    `axis_calculate_wavelength` / `limb_calculate_wavelength` build args
    (default `True`). Stable signatures do not change.

## Phase 3: Writer, loader and errors (stories 1, 2 and 4)

- [x] T010 [P] [US4] [M] Test: the writer, its kinds and its errors (FR-011, FR-013, story 4, SC-005).
  - Files: `tests/unit/modelling/test_recipe_writer.py`
  - Needs: T003
  - Wave: 3
  - Done when: `pytest tests/unit/modelling/test_recipe_writer.py -q` fails with the stubs, then passes after T011.
  - Context: `model_to_recipe(model, data_reference=None) -> dict` in
    `_recipe_writer`. Tests: a fault with a `FaultDisplacement(hw=Ones(), fw=<cubic>)`
    gives `profile.type == "displacement"` and cubic `constraints` in row
    order; the default profile gives `{type: BaseFault}`; abut side 1/-1;
    `geometry_updates` kept; an erosional unconformity gives an
    `unconformities` entry and `cut_by` entries with `keep`. Errors
    (`RecipeError`, message names the feature or setting): a
    `LambdaGeologicalFeature` added with `model._add_feature`; `model.dtm`
    set; a callable in a creation argument; a splay with a user region
    function. An unknown plain key (`damp=True`) gives one `UserWarning`
    that names the feature and `damp`, and the key is not written (OP1).
    The output passes `validate_recipe`.

- [x] T011 [US1] [M] Implement the writer `model_to_recipe`.
  - Files: `LoopStructural/modelling/core/_recipe_writer.py`
  - Needs: T005, T009, T010
  - Wave: 5
  - Done when: `pytest tests/unit/modelling/test_recipe_writer.py -q` passes.
  - Context: Follow `plan.md` D9 steps 1 to 4 and the closed lists of D3.
    Settings come from `_recipe_parameters["params"]`; for `foliation`,
    `domain_fault`, `folded_foliation` the closed keys in
    `builder.build_arguments` (not `nelements`, not `interpolatortype`)
    replace them. `faults` = names in `builder.faults` (frames:
    `builders[0]`), of the original feature when `_recipe_source` exists.
    Unconformity regions -> `cut_by` with `keep = "below" if r.sign else "above"`;
    skip a region whose parent is the feature itself. `_plain(value, place)`
    converts numpy and enums, and raises `RecipeError` for functions and
    objects. Last step: `validate_recipe(recipe)`.

- [x] T012 [P] [US2] [M] Test: the loader, the build order and the load errors (FR-008, FR-009, story 2, SC-005).
  - Files: `tests/unit/modelling/test_recipe_loader.py`
  - Needs: T003
  - Wave: 3
  - Done when: `pytest tests/unit/modelling/test_recipe_loader.py -q` fails with the stubs, then passes after T013.
  - Context: `build_order(recipe: RecipeV2) -> list[str]`,
    `model_from_recipe(model_class, recipe: dict, base_path=None)`.
    Tests with hand-written dicts: the order puts `fault_0` before
    `group_0` when `group_0.faults == ["fault_0"]`; a file in a valid order
    keeps its order; reversed file order gives the same model values
    (story 2 scenario 3); a cycle `a -> b -> a` raises `RecipeError` with
    `cycle of relations`; `faults: ["fault_9"]` names the place
    `model.features[i] (name).faults[0]`; `version: 3` names `3` and `2`;
    a missing reference CSV raises `FileNotFoundError` with the path; a
    relative CSV path reads from `base_path`; a feature with no data raises
    `RecipeError` "no data for this feature" (OP2). A loaded model is not
    built.

- [x] T013 [US2] [M] Implement the loader and `add_explicit_unconformity`.
  - Files: `LoopStructural/modelling/core/_recipe_loader.py`, `LoopStructural/modelling/core/_model_relationships.py`
  - Needs: T005, T009, T012
  - Wave: 5
  - Done when: `pytest tests/unit/modelling/test_recipe_loader.py -q` passes.
  - Context: Follow `plan.md` D8. `build_order`: check names and kinds,
    cycle check on build and region edges, Kahn on build edges with the
    smallest file index first. `model_from_recipe`: version dispatch
    (version 1 calls `ModelSerializer._from_recipe_v1`, import inside the
    function), `validate_recipe`, box, `position_tolerance`, data
    (`pd.read_csv(path, float_precision="round_trip")`), column with unit
    values and `group_mapping`, then create in `explicit_relations(model)`
    with `faults=list(reversed(entry.faults))`; fault `steps`, abuts
    (`positive=(side == 1)`), splays, `geometry_updates`; `fold`/`frame`
    blocks; unconformities after their base; finally `cut_by` and
    `regions` in file order. `add_explicit_unconformity(model, feature,
    value, onlap)` as in D8.

- [x] T014 [P] [US3] [M] Test: version 1 files load as before, and update the old recipe tests (FR-012, SC-002, story 3).
  - Files: `tests/unit/modelling/test_recipe_v1.py`, `tests/unit/modelling/test_geological_model.py`
  - Needs: T001, T003
  - Wave: 3
  - Done when: `pytest tests/unit/modelling/test_recipe_v1.py tests/unit/modelling/test_geological_model.py -q` fails before T015, then passes after T015.
  - Context: Load each file of `tests/unit/modelling/data/recipe_v1/` with
    `GeologicalModel.load_recipe` (for `reference.json`,
    `monkeypatch.chdir` to the data folder). Assert what the present tests
    assert: box dict, data frame, column dict, feature names, and
    `restored.features[0].faults` names for `features_and_faults.json`.
    `fault.json`: every feature is a foliation and exactly one `UserWarning`
    contains "version 1". In `test_geological_model.py`, change the recipe
    tests to version 2: `recipe["version"] == 2`, `data_source` keys stay;
    `to_recipe_json` warns `DeprecationWarning`; JSON files still round
    trip. Remove the tests that assign `feature_a.faults` by hand (version 1
    only; now in `test_recipe_v1.py`).

- [x] T015 [US1] [M] Connect the serializer and the `GeologicalModel` recipe methods.
  - Files: `LoopStructural/modelling/core/_model_serializer.py`, `LoopStructural/modelling/core/geological_model.py`
  - Needs: T007, T009, T011, T013, T014
  - Wave: 6
  - Done when: `pytest tests/unit/modelling -k recipe -q` and `pytest tests/unit/modelling/test_geological_model.py tests/unit/test_public_api_contract.py -q` pass, except the solved-field tests that wait for T017.
  - Context: Use the method table of `plan.md` D9. Move the present
    `from_recipe_dict` body to `ModelSerializer._from_recipe_v1` unchanged,
    plus one `warnings.warn(..., UserWarning)` when an entry has
    `kind == "fault"` (text in D9). Delete the version 1 writer and
    `feature_recipe_kind`. `to_recipe_json` warns `DeprecationWarning`.
    New keyword-only arguments: `from_recipe_dict(..., *, base_path=None)`,
    `save_recipe(..., *, solved_fields=False)`,
    `load_recipe(..., *, solved_fields=True)`. `load_recipe` passes
    `base_path=Path(filename).parent`. Update the docstrings (YAML,
    version 2). Methods stay `@public_api(tier="provisional")`.

- [x] T016 [P] [US1] [M] Test: solved-field file and no solve on load (FR-015, SC-008).
  - Files: `tests/unit/modelling/test_recipe_solved_fields.py`
  - Needs: T003
  - Wave: 3
  - Done when: `pytest tests/unit/modelling/test_recipe_solved_fields.py -q` fails with the stubs, then passes after T015 and T017.
  - Context: Build a small model (one fault, two groups, one erosional
    unconformity, `nelements=500`), `update()`, then
    `save_recipe(tmp/"m.yaml", solved_fields=True)`. Assert `m.fields.npz`
    exists and its `__metadata__` JSON has `schema ==
    "LoopStructural.SolvedFields"`, `version == 1`, `recipe_sha256`.
    Patch `loop_interpolation.DiscreteInterpolator.solve_system` and
    `BaseFoldRotationAngleProfile.fit` with counters; `load_recipe` and one
    `evaluate_model` give count 0 and values equal within
    `1e-8 * box size`. A changed recipe file raises `RecipeError` (OP6).
    `save_recipe(..., solved_fields=True)` on a model that is not built
    raises `RecipeError` "not built". `solved_fields=False` ignores the file.

- [x] T017 [US1] [M] Implement `save_solved_fields` and `load_solved_fields`.
  - Files: `LoopStructural/modelling/core/_recipe_io.py`
  - Needs: T007, T016
  - Wave: 5
  - Done when: `pytest tests/unit/modelling/test_recipe_solved_fields.py -q` passes after T015.
  - Context: Format and rules of `plan.md` D6. Keys are builder names;
    values `builder.interpolator.c`; `__metadata__` 0-d string array of the
    D6 JSON. Find builders as `_interpolated_features` in
    `tests/fault_evaluation/models.py`; fold state for each builder that
    has a `fold` (fields `fold_axis`, `invert_norm`, `fold_axis_rotation`,
    `fold_limb_rotation` with `type`, `rotation_angle`,
    `fold_frame_coordinate`, `params`, `evaluation_points`). Supports must
    subclass `BaseStructuredSupport` from
    `loop_common.supports._3d_base_structured`. Load sets support geometry,
    `onGeometryChange()`, `c`, `up_to_date`, `_up_to_date`,
    `builder._feature.faults = builder.faults`, fold profiles with
    `add_observer`. No solve, no fit.

- [x] T018 [P] [US2] [M] Test: one changed setting for each of FR-001 to FR-007 (SC-004).
  - Files: `tests/unit/modelling/test_recipe_settings.py`
  - Needs: T003
  - Wave: 3
  - Done when: `pytest tests/unit/modelling/test_recipe_settings.py -q` fails with the stubs, then passes after T015.
  - Context: For each test: write a base recipe from a small script model,
    change one value in the dict, load and `update()`; make the same change
    in a second script; compare with `compare_models` logic (grid values
    within `1e-8 * box size`). Changes: FR-001 `regularisation` of a
    foliation; FR-002 `displacement`, `steps` and a cubic profile point of a
    fault; FR-003 the `faults` list of a foliation; FR-004 the `value` of an
    erosional and of an onlap unconformity; FR-005 `limb_wl` of a folded
    foliation (data `load_noddy_single_fold`, `nelements=1000`) and a `fold`
    block; FR-006 a `frame` block; FR-007 a unit `max_value` (check
    `evaluate_model`) and a `positive` region. Small models
    (`nelements<=2000`).

- [x] T019 [US1] [M] Express the 20 fault evaluation models as recipes (FR-016, SC-003).
  - Files: `tests/fault_evaluation/models.py`, `tests/fault_evaluation/test_recipes.py`
  - Needs: T009, T020
  - Wave: 4
  - Done when: `pytest tests/fault_evaluation/test_recipes.py tests/fault_evaluation/test_golden.py -q` passes after T015 and T017.
  - Context: In `models.py`, the `faulted_fold` model passes
    `limb_calculate_wavelength=_RECIPES["special"][name]["calculate_wavelength"]`
    to `create_and_add_folded_foliation` and removes the hand fit in the
    `solve` branch. Do not change `data/fields.npz`. `test_recipes.py`:
    parametrize over `model_names()` without `"plugin"` (20 names). For
    each: `m = _build_recipe(name, solve=True)`; `save_recipe(tmp/"r.yaml",
    solved_fields=True)`; scenario 1: `load_recipe`, solve count 0,
    `compare_models` (import from `tests/integration/recipe_examples.py`);
    scenario 2: `load_recipe(..., solved_fields=False)`, `update()`,
    compare; scenario 3: `dump_recipe_yaml(loaded.to_recipe_dict())` equals
    the first text.

- [x] T020 [P] [US1] [M] Test: round trip of every example model of spec 008 FR-001 (SC-001, story 1).
  - Files: `tests/integration/recipe_examples.py`, `tests/integration/test_recipe_examples.py`
  - Needs: T003
  - Wave: 3
  - Done when: `pytest tests/integration/test_recipe_examples.py -q` fails with the stubs, then passes after T015 and T017.
  - Context: `recipe_examples.py`: `compare_models(a, b, rtol_box=1e-8)`
    (grid of 20 x 20 x 20 cell centres; every feature value, each frame
    coordinate, and `evaluate_model`; equal NaN positions; max difference
    `<= rtol_box * max(maximum - origin)`), and one function for each model
    of: `examples/1_basic` plot_2, plot_4, plot_5, plot_6, plot_7;
    `examples/2_fold` all three; `examples/3_fault` all four;
    `examples/4_advanced` plot_1 and plot_3. Copy only the model code (no
    plots, no viewer). An example with several models gives several
    functions. `pytest.importorskip` for a missing optional package.
    `test_recipe_examples.py` runs the three scenarios of T019 for each.
    `NONDETERMINISTIC_CASES = {}`: add a case only with its measured
    difference; such a case skips scenario 2 (OP7, plan "Tests").

## Phase 4: Finish

- [x] T021 [Finish] [S] Document recipe version 2 in `API.md` and `ROADMAP.md`.
  - Files: `API.md`, `ROADMAP.md`
  - Needs: T015
  - Wave: 7
  - Done when: `grep -n "version 2" API.md ROADMAP.md` finds the new text and `pytest tests/unit/test_public_api_contract.py -q` passes.
  - Context: `API.md` "Model recipe serialization": replace the version 1
    text. Version 2, YAML 1.2 (`ruamel.yaml`), schema file
    `LoopStructural/modelling/core/recipe_v2.schema.json`, closed settings
    for each kind, explicit relations, build order from the relations,
    `save_recipe(filename, data_reference=None, *, solved_fields=False)`,
    `load_recipe(filename, *, solved_fields=True)`, solved-field file
    `<stem>.fields.npz`, version 1 JSON still loads, `to_recipe_json` and
    JSON writes deprecated, removed at 2.0. `ROADMAP.md`: add a dated
    (2026-12-02 or the merge date) decision entry for spec 012 with the
    same points. ASD-STE100 text.

- [x] T022 [Finish] [M] Run the merge gates and fix the failures.
  - Files: `LoopStructural/modelling/core/`, `tests/unit/modelling/`, `tests/fault_evaluation/test_recipes.py`, `tests/integration/`
  - Needs: T001, T002, T003, T004, T005, T006, T007, T008, T009, T010, T011, T012, T013, T014, T015, T016, T017, T018, T019, T020, T021
  - Wave: 8
  - Done when: `ruff check LoopStructural packages && pytest` passes.
  - Context: Constitution merge gate. Fix only failures caused by this
    spec. Do not change golden files or tolerances. Report the run time of
    `tests/integration/test_recipe_examples.py` (OP7) and every entry of
    `NONDETERMINISTIC_CASES`.

## Wave table

| Wave | Tasks | Tier [S] | Tier [M] |
|---|---|---|---|
| 1 | T001, T002, T008 | 0 | 3 |
| 2 | T003, T009 | 0 | 2 |
| 3 | T004, T006, T010, T012, T014, T016, T018, T020 | 1 | 7 |
| 4 | T005, T007, T019 | 0 | 3 |
| 5 | T011, T013, T017 | 0 | 3 |
| 6 | T015 | 0 | 1 |
| 7 | T021 | 1 | 0 |
| 8 | T022 | 0 | 1 |

## Critical path

T002 -> T003 -> T004 -> T005 -> T011 -> T015 -> T021 -> T022

## Dependencies

- Setup: T001 (version 1 files, present code) and T002 (dependencies) start
  at once. T001 comes before any change of `_model_serializer.py`.
- Foundation: T003 adds the module stubs. T008 -> T009 add the hooks in the
  present code.
- The test tasks of wave 3 need only the stubs. Each implementation task
  needs its test: T004 -> T005 (schema), T006 -> T007 -> T017 (files and
  solved fields), T010 -> T011 (writer), T012 -> T013 (loader).
- T015 connects the public methods. It needs the writer, the loader, the
  reader and T014.
- The round-trip suites T019 (fault evaluation models) and T020 (examples)
  pass after T015 and T017.
- Finish: T021 (docs) and T022 (merge gates).
