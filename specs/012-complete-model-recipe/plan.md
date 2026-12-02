# Implementation plan: Complete model recipe

**Feature**: `012-complete-model-recipe`
**Date**: 2026-12-02
**Spec**: [spec.md](spec.md)

<!-- A plan says HOW. Write in ASD-STE100 Simplified Technical English. -->

## Open points

Each open point has a default. The tasks use the default. No open point
blocks a task. The maintainer can change a default before the task starts.

| Id | Question | Default (used by the tasks) | Tasks that use it |
|---|---|---|---|
| OP1 | The writer finds a creation argument that is not in the closed list of its kind (for example `damp`, `interpolator_type`, or the processor columns `centreEasting` and `avgNormalEasting`). Error or drop? | Drop the key and give one `UserWarning` for each feature that names the feature and the keys. The present code ignores these keys, so the model does not change. A value that is not plain data (a function, an object) is always an error (FR-013). Risk: a key that has an effect and is not in a closed list is lost. The round-trip tests of SC-001 and SC-003 find this for the examples. | T011 |
| OP2 | A hand-written recipe has a feature with no data. The script logs "No data for X, skipping" and returns `None`; it gives no error (spec edge case "the same error as the script gives"). | The loader raises `RecipeError` with the place and the text "no data for this feature". A skipped feature makes the relations of other features wrong. | T013 |
| OP3 | What do the deprecated JSON write methods (`to_recipe_json`, `save_recipe` to a `.json` file) write? | A version 2 recipe as JSON, with a `DeprecationWarning`. The loader reads `.json` with the JSON reader and selects the version from the `version` key. No version 1 writer stays. | T014 |
| OP4 | A script changes the fault geometry through the builder after the fault is made (`builder.fault_minor_axis = 6.0`). Each change makes the fault data again and grows the fault support box again (`FaultBuilder.update_geometry` uses the last box). The final values alone do not give the same model. | The fault entry keeps the creation values and an ordered list `geometry_updates`. The loader applies the updates in order through the same property setters. The last value of each property is in the recipe (spec edge case). | T007, T011, T013 |
| OP5 | Schema library. | Pydantic 2 models are the schema. `pydantic` is already a dependency of `loop-common`; this spec adds it to `LoopStructural` explicitly. The published file `recipe_v2.schema.json` is made from the models with `model_json_schema()`. A test keeps the file and the models equal. No `jsonschema` dependency. | T002, T005 |
| OP6 | The solved-field file belongs to another recipe (its digest is different). | `RecipeError`. The user loads with `solved_fields=False` and builds again. | T012 |
| OP7 | The example round-trip tests (SC-001) build each example three times at full resolution. This adds minutes to `pytest`. | Keep them in `tests/integration/` in the default `pytest` run, as the present fold integration tests. Spec 008 decides the CI split. | T018, T019 |

## Answers

(empty)

## Summary

Replace the version 1 recipe with a complete version 2 recipe in YAML 1.2.
A version 2 recipe describes every built-in feature kind, its settings as a
closed list of keys, and every relation as an explicit list of names. The
loader validates the recipe against a published schema, finds the build
order from the relations, and makes the model through the present
`create_and_add_*` methods. Automatic order-based relations are switched off
while it loads. The writer reads the creation arguments that
`GeologicalModel.create_and_add_feature` records on each feature, the
present relation objects, and the present fault state. It fails for a part
that has no recipe form. An optional `.fields.npz` file next to the recipe
holds the solved fields, so that a recipe loads with no solve. Version 1
JSON recipes still load.

## Technical context

- `ModelSerializer` in `LoopStructural/modelling/core/_model_serializer.py`
  holds the version 1 code. `GeologicalModel` keeps thin `@public_api`
  wrappers (`to_recipe_dict`, `from_recipe_dict`, `to_recipe_json`,
  `from_recipe_json`, `save_recipe`, `load_recipe`), all
  `tier="provisional"`. The stable API snapshot
  (`tests/fixtures/api_surface_snapshot.json`) does not contain them.
- All `create_and_add_*` methods go through
  `GeologicalModel.create_and_add_feature(feature_type, name, **params)` and
  `FeatureBuilderRegistry`. This is the one place to record creation
  arguments.
- `ModelFeatureFactory` (`_model_feature_factory.py`) makes each kind.
  `build_foliation` and `build_fault` take an explicit `faults` list
  (`None` means all faults that exist now). `build_fold_frame`,
  `build_folded_foliation`, `build_folded_fold_frame` and
  `build_domain_fault` always add all faults.
- `FeatureRelationshipManager.add_faults` walks the given list in reverse
  and appends each fault to `builder.faults`. So `builder.faults` is in
  restore order (youngest first).
- Order-based relations run in these places:
  `GeologicalModel._add_feature` (`add_domain_fault_above`,
  `add_unconformity_above`), `build_fault`
  (`add_unconformities_above_fault`), `build_domain_fault`
  (`add_domain_fault_below`), `add_unconformity` and
  `add_onlap_unconformity` (they cut the features back to the last
  boundary, and the erosional one truncates the older faults).
- A cut is an `UnconformityFeature(parent, value, sign)` in the `regions`
  of a feature. `sign=True` keeps the part where `parent <= value`
  ("below"); `sign=False` keeps "above". `get_feature_relations` already
  reports this as `truncated_by` with `keep`.
- An abut is a `PositiveRegion` or `NegativeRegion` in `fault.abut[host]`
  and in `fault[0].regions`. A splay is `fault.builder.add_splay(host)`;
  `from_processor` stores the region in `fault.splay[host]`. The default
  splay region is a closure named `default_splay_region`.
- `FaultSegment.steps` (default 10), `FaultSegment.displacement` and
  `FaultSegment.faultfunction` are plain attributes. The built-in profiles
  are in `fault/_fault_function.py`: `Ones`, `Zeros`, `smooth_peak`,
  `CubicFunction`, `Composite`, `FaultDisplacement`, and the shared
  instances `BaseFault.fault_displacement` and
  `BaseFault3D.fault_displacement`.
- `FoldedFeatureBuilder.set_fold_axis` and `set_fold_limb_rotation` fit the
  fold profiles with `params={'wavelength': ...}` only. The `faulted_fold`
  model of `tests/fault_evaluation/models.py` fits the limb profile by hand
  with `calculate_wavelength=False`.
- `tests/fault_evaluation/models.py` stores solved fields in
  `data/fields.npz`: one array of coefficients for each builder and a JSON
  `__metadata__` with the support geometry and the fold profile states. The
  solved-field file of this plan uses the same method.
- `StratigraphicColumn.to_dict` drops `group_mapping` and the unit values
  (`min_value`, `max_value`). `BoundingBox.to_dict` keeps the local origin
  and rotation.
- No YAML library is a dependency of `LoopStructural`. `loop-common` depends
  on `pyyaml` (YAML 1.1) and `pydantic`.

## Constitution check

| Rule | Result | How the plan agrees |
|---|---|---|
| Merge gate: `pytest` and `ruff check LoopStructural packages` pass | Pass | Every task has a `pytest` command. T020 runs both gates. |
| Numpy-style docstrings (`D`) and type hints (`ANN`) for new code | Pass | All new modules have numpy docstrings and full type hints. |
| Lint target py39 | Pass | Pydantic models use `typing.Optional`, `Union`, `List`, `Dict`, `Literal`, `Annotated`. They do not use `X | None` in fields that pydantic evaluates at run time. |
| `ROADMAP.md` is the architecture reference; update it when a decision changes | Pass | T020 records the recipe version 2 decision (YAML 1.2, closed settings, explicit relations, solved-field file) in `ROADMAP.md`. |
| Stages ship independently testable and reversible | Pass | The change is in new modules and small hooks. Version 1 recipes still load. No golden file changes. |
| Public `GeologicalModel` API is a hard boundary | Pass | No stable signature changes. The recipe methods are provisional (`API.md`). New keyword arguments are keyword-only and have defaults. `API.md` records the changes. |
| QGIS plugin stays separate | Pass | `_feature_converters` does not change. The `plugin` model is out of scope (C-007). |
| Specs live in `specs/NNN-name/` | Pass | This file. |
| Release-please per-package paths | Pass | No new package. |
| Principle VII (no feature that the spec does not need) | Pass | No editor, no new public string API, no intrusion support, no `surfe` interpolator, no version 1 writer. |

## Design

### D1. Dependencies

Add to `pyproject.toml` `[project] dependencies`, to `conda/meta.yaml`
`requirements: run`, and to `requirements.txt`:

- `ruamel.yaml>=0.18`. Reason: it is the maintained Python library that
  reads and writes YAML 1.2 by default. YAML 1.2 reads `1e-08` as a float,
  and `yes`, `no`, `on`, `off` as strings. PyYAML reads YAML 1.1 only, so it
  reads `1e-08` as a string (spec Context). ruamel.yaml has a pure-Python
  mode (`pure=True`), so the result does not depend on a C extension. It is
  on PyPI and conda-forge.
- `pydantic>=2` (OP5). It is already installed through `loop-common`.

Add `"modelling/core/recipe_v2.schema.json"` to
`[tool.setuptools.package-data] LoopStructural`.

### D2. Recipe version 2 document

Header and model section (all keys closed; `?` means optional):

```yaml
schema: LoopStructural.GeologicalModelRecipe
version: 2
model:
  bounding_box:            # BoundingBox.to_dict()
    origin: [0.0, 0.0, -1000.0]
    maximum: [1000.0, 1000.0, 0.0]
    nsteps: [50, 50, 25]
    local_origin?: [0.0, 0.0, -1000.0]
    local_rotation?: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
  stratigraphic_column:
    elements:              # top to bottom, StratigraphicColumn.to_dict() order
      - {name: unit_0_high, colour: '#1f77b4', thickness: 50.0, uuid: '…', id: 0,
         min_value: 50.0, max_value: 1500.0}
      - {name: unconformity_1, uuid: '…', unconformity_type: erode}
    group_mapping: {Group_0: group_0}
  data_source: null | {kind: inline, dataframe: {columns: [...], index: [...], data: [[...]]}}
                    | {kind: reference, path: data.csv}
  position_tolerance: null | 0.5
  features: [ ... ]        # see D3; order has no meaning
  unconformities: [ ... ]  # see D4; order has no meaning
```

Rules:

- `schema` is the literal `LoopStructural.GeologicalModelRecipe`.
  `version` is the integer `2`.
- A unit element has the keys `name` (str), `colour` (str, list of numbers,
  or null), `thickness` (number or null), `uuid` (str or null), `id` (int or
  null), `min_value` (number or null), `max_value` (number or null). An
  unconformity element has `name`, `uuid`, `unconformity_type`
  (`erode` or `onlap`).
- A relative `path` of a reference data source is relative to the folder of
  the recipe file (`from_recipe_dict` with no `base_path`: the current
  folder). The loader reads it with
  `pd.read_csv(path, float_precision="round_trip")`.
- A number keeps its type: an integer stays an integer and a float stays a
  float (`Number = Union[StrictInt, StrictFloat]`), so that a written recipe
  written again gives the same text (story 1 scenario 3).

### D3. Feature entries

Each entry has `name` (str, unique in `features`) and `kind`. The kind
selects the closed key list (pydantic discriminated union on `kind`,
`extra="forbid"` on every model).

| Key | foliation | fault | domain_fault | fold_frame | folded_foliation | folded_fold_frame |
|---|---|---|---|---|---|---|
| `data_source?` (inline or reference, as D2; default: rows of the model data with `feature_name == name`) | yes | yes | no | yes | yes | yes |
| `faults` (list of fault names, restore order, youngest first; default `[]`) | yes | yes | yes | yes | yes | yes |
| `cut_by` (list of cut entries, default `[]`) | yes | yes | yes | yes | yes | yes |
| `regions` (list of region entries, default `[]`) | yes | yes | yes | yes | yes | yes |
| `settings` (closed map, default `{}`) | SCALAR | FAULT | SCALAR | FRAME | SCALAR + FOLD | FRAME + FOLD − `invert_fold_norm` |
| `fold_frame` (name of a `fold_frame` or `folded_fold_frame`) | no | no | no | no | required | required |
| `fold?` (fold added after creation, see below) | yes | no | no | no | no | no |
| `frame?` (conversion to a structural frame, see below) | yes | no | no | no | no | no |
| `displacement` (number) | no | required | no | no | no | no |
| `steps` (int, default 10) | no | yes | no | no | no | no |
| `profile` (profile entry, default `{type: BaseFault}`) | no | yes | no | no | no | no |
| `abuts` (list of `{fault: name, side: 1 or -1}`, default `[]`) | no | yes | no | no | no | no |
| `splays` (list of fault names, default `[]`) | no | yes | no | no | no | no |
| `geometry_updates` (list of one-key maps, default `[]`, OP4) | no | yes | no | no | no | no |

`fold` and `frame` are not allowed together.

Closed settings lists (the keys are the keyword names of the present
`create_and_add_*` methods, so that a recipe reads like a script):

- **SCALAR**: `interpolatortype` (one of `FDI`, `PLI`, `P1`, `P2`, `P2Fold`,
  `DFI`, `FDI_CN`, `P1_CN`), `nelements` (number), `buffer`,
  `regularisation`, `cpw`, `npw`, `gpw`, `tpw`, `ipw`, `cgw`, `tol`,
  `position_tolerance` (numbers), `solver` (str), `solver_kwargs`
  (closed map: `maxiter` int, `rtol` number, `atol` number).
- **FRAME**: the SCALAR keys except `cgw`, with `regularisation` a number or
  a list of 3 numbers, and also `w1`, `w2`, `w3` (numbers), `step` (int),
  `orthogonal_sample_rule` (`centroid`, `gauss4` or null).
- **FAULT**: the FRAME keys and also `fault_slip_vector`,
  `fault_normal_vector`, `fault_center` (lists of 3 numbers or null),
  `major_axis`, `minor_axis`, `intermediate_axis`, `fault_dip`,
  `fault_pitch` (number or null), `fault_buffer`, `fault_trace_anisotropy`,
  `fault_dip_anisotropy`, `fault_bounding_box_buffer` (numbers), `points`,
  `force_mesh_geometry` (bool).
- **FOLD**: `fold_axis` (list of 3 numbers or null), `av_fold_axis` (bool),
  `axis_wl`, `limb_wl` (number or null), `axis_calculate_wavelength`,
  `limb_calculate_wavelength` (bool, new, D7), `svario` (bool),
  `axis_profile_type`, `limb_profile_type` (`FOURIER_SERIES` or
  `TRIGONOMETRIC`), `invert_fold_norm` (bool), `fold_orientation`,
  `fold_axis_w`, `fold_normalisation`, `fold_norm` (numbers),
  `fold_regularisation` (list of 3 numbers), `fold_weights` (closed map:
  `fold_orientation`, `fold_axis_w`, `fold_normalisation`, `fold_norm`
  numbers, `fold_regularisation` list of 3 numbers, `dgz_alignment`
  `none`/`warn`/`correct`, `sample_rule` `centroid`/`gauss4`).

Blocks of a foliation:

- `fold: {fold_frame: <name>, settings: <FOLD>}` means
  `model.add_fold_to_feature(name, model[fold_frame], **settings)` after
  the foliation is made.
- `frame: {settings: {buffer?: number}}` means
  `model.convert_feature_to_structural_frame(name, **settings)` after the
  foliation is made.

Profile entry (`profile` of a fault), discriminated on `type`:

```yaml
profile: {type: BaseFault}                 # BaseFault.fault_displacement
profile: {type: BaseFault3D}               # BaseFault3D.fault_displacement
profile:                                   # a FaultDisplacement
  type: displacement
  scale: 0.5
  gx: <function>
  gy: <function>
  gz: <function>
# <function>, discriminated on type:
{type: ones} | {type: zeros} | {type: smooth_peak}
{type: composite, positive: <function>, negative: <function>}
{type: cubic, constraints: [{type: value, x: 0.0, y: -1.0}, {type: gradient, x: 0.0, y: 0.0}],
 lim: [-1.0, 1.0], min: -99999, max: 999999}
```

`constraints` keeps the order of the rows of `CubicFunction.A` (a row with
last coefficient `1.0` is a value row, else a gradient row). The order
changes the least-squares sums in the last bit.

Cut entry: `{feature: <name of a non-unconformity feature>, value: number,
keep: below | above}`. It means `target.add_region(r)` where `r` is the
model unconformity object with the same parent, value and sign if one
exists, else a new `UnconformityFeature(model[feature], value,
sign=(keep == "below"))`.

Region entry: `{kind: everywhere}` (a `RegionEverywhere`), or
`{kind: positive | negative, feature: <name>, vector?: [3], point?: [3]}`
(a `PositiveRegion` or `NegativeRegion` of that feature).

Geometry update: a map with exactly one of the keys `fault_normal_vector`,
`fault_slip_vector`, `fault_strike_vector`, `fault_centre` (list of 3
numbers or null), `fault_minor_axis`, `fault_major_axis`,
`fault_intermediate_axis` (number or null). The loader runs
`setattr(fault.builder, key, value)` for each, in order.

### D4. Unconformity entries

```yaml
unconformities:
  - {feature: strati2, value: 0.0, type: erosional}
  - {feature: nconf, value: 0.0, type: onlap}
```

`feature` names a `foliation`, `folded_foliation` or `domain_fault` entry.
The pair (`feature`, `value`) is unique. The loader makes it with
`FeatureRelationshipManager.add_explicit_unconformity` (D8). This adds the
inverse region to the base feature (as the present methods do) and adds the
unconformity object to the model. The features that the unconformity cuts,
and the faults that it truncates, have a cut entry for it (D3). The
unconformity itself cuts nothing.

### D5. Schema module

New file `LoopStructural/modelling/core/_recipe_schema.py`:

```python
RECIPE_SCHEMA_NAME: str = "LoopStructural.GeologicalModelRecipe"
RECIPE_VERSION: int = 2

class RecipeError(ValueError):
    """A recipe is not valid, or a model has a part with no recipe form."""

class RecipeV2(pydantic.BaseModel): ...   # D2 to D4, model_config = ConfigDict(extra="forbid")

def validate_recipe(data: dict) -> RecipeV2: ...
def recipe_json_schema() -> dict: ...      # RecipeV2.model_json_schema()
def format_validation_error(error: pydantic.ValidationError, data: dict) -> str: ...
```

Pydantic class names (all in this module, all `extra="forbid"`):
`RecipeV2`, `ModelSection`, `BoundingBoxEntry`, `ColumnEntry`,
`UnitEntry`, `ColumnUnconformityEntry`, `InlineDataSource`,
`ReferenceDataSource`, `SolverKwargs`, `FoldWeights`, `ScalarSettings`,
`FrameSettings`, `FaultSettings`, `FoldSettings`,
`FoldedFoliationSettings`, `FoldedFoldFrameSettings`, `FoldBlock`,
`FrameBlock`, `CutEntry`, `RegionEntry`, `AbutEntry`, `GeometryUpdate`,
`ProfileFunction` (union), `CubicConstraint`, `FaultProfile` (union),
`FoliationEntry`, `FaultEntry`, `DomainFaultEntry`, `FoldFrameEntry`,
`FoldedFoliationEntry`, `FoldedFoldFrameEntry`, `UnconformityEntry`.

`validate_recipe` raises `RecipeError(format_validation_error(...))`.
The message has one line for each pydantic error:
`<place>: <problem>`. The place joins the `loc` items with `.`, writes an
integer as `[i]`, removes a discriminator tag item, and adds the entry name
after a `features[i]` item, for example
`model.features[2] (strati).settings.regularisaton: unknown key`.
`extra_forbidden` gives "unknown key", `missing` gives "missing key", other
errors give the pydantic `msg`.

Published schema: `LoopStructural/modelling/core/recipe_v2.schema.json`,
the output of `json.dumps(recipe_json_schema(), indent=2, sort_keys=True)`
and a final newline. A test fails if the file and the function differ.

### D6. YAML, files and solved fields

New file `LoopStructural/modelling/core/_recipe_io.py`:

```python
def dump_recipe_yaml(recipe: dict) -> str: ...
def parse_recipe_text(text: str, *, json_format: bool) -> dict: ...
def read_recipe_file(path: str | pathlib.Path) -> dict: ...
def write_recipe_file(recipe: dict, path: str | pathlib.Path) -> None: ...
def recipe_digest(recipe: dict) -> str: ...
def solved_fields_path(recipe_path: str | pathlib.Path) -> pathlib.Path: ...
def save_solved_fields(model: GeologicalModel, path: str | pathlib.Path, recipe: dict) -> None: ...
def load_solved_fields(model: GeologicalModel, path: str | pathlib.Path, recipe: dict) -> None: ...
```

- YAML: `ruamel.yaml.YAML(typ="safe", pure=True)`. Write with
  `default_flow_style=None` (leaf lists in flow style). A float
  representer writes `repr(x)`; it adds `.0` when the text has no `.`, `e`
  or `n`; it writes `.nan`, `.inf` and `-.inf`. The dumper keeps the key
  order of the dict.
- `parse_recipe_text(text, json_format=True)` uses `json.loads`; else the
  YAML loader. A result that is not a dict is a `RecipeError`.
- `read_recipe_file`: a missing file is a `FileNotFoundError` with the
  path. A `.json` suffix uses the JSON reader; all other suffixes use the
  YAML reader.
- `write_recipe_file`: a `.json` suffix gives a `DeprecationWarning` and
  writes `json.dumps(recipe, indent=2)` (OP3); all other suffixes write
  `dump_recipe_yaml(recipe)`.
- `recipe_digest(recipe)` is the SHA-256 hex digest of
  `json.dumps(recipe, sort_keys=True, separators=(",", ":"), allow_nan=True)`.
- `solved_fields_path(p)` is `p.parent / (p.stem + ".fields.npz")`.

Solved-field file (`numpy.savez_compressed`):

- One float64 array for each interpolated builder. The key is the builder
  name (`strati`, `fault_0__0`, `s1__2`). The array is
  `builder.interpolator.c`.
- Key `__metadata__`: a 0-d string array with this JSON:

```json
{
  "schema": "LoopStructural.SolvedFields",
  "version": 1,
  "recipe_sha256": "<recipe_digest(recipe)>",
  "fields": {
    "<builder name>": {
      "support_type": "StructuredGrid",
      "origin": [0.0, 0.0, 0.0],
      "step_vector": [1.0, 1.0, 1.0],
      "nsteps": [10, 10, 10],
      "rotation_xy": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
      "dof": 1331
    }
  },
  "folds": {
    "<builder name of a FoldedFeatureBuilder>": {
      "fold_axis": [0.0, 0.0, 1.0],
      "invert_norm": false,
      "fold_axis_rotation": null,
      "fold_limb_rotation": {
        "type": "FourierSeriesFoldRotationAngleProfile",
        "rotation_angle": [], "fold_frame_coordinate": [],
        "params": {"c0": 0.0, "c1": 0.0, "c2": 0.0, "w": 1.0},
        "evaluation_points": []
      }
    }
  }
}
```

- The builders are the builders of each model feature (a frame has three)
  that have an `interpolator` with a `support`, once each, found as
  `_interpolated_features` in `tests/fault_evaluation/models.py` does.
- `save_solved_fields` raises `RecipeError` if a builder is not up to date
  ("feature X is not built; call model.update()"), or if a support is not a
  subclass of `BaseStructuredSupport` (from `loop_common.supports._3d_base_structured`).
- `load_solved_fields` raises `RecipeError` if the digest differs (OP6), if
  a builder has no array, or if the support type or `dof` differs. It sets
  the support geometry and `onGeometryChange()`, `interpolator.c`,
  `interpolator.up_to_date = True`, `builder._up_to_date = True`,
  `builder._feature.faults = builder.faults`, and the fold state, in the
  same way as `_apply_fields` in `tests/fault_evaluation/models.py`. It
  runs no solve and no profile fit.

### D7. Hooks in the present code

- `GeologicalModel.create_and_add_feature`: after the registry returns,
  find `target = self.features[self.feature_name_index[name]]` if `name`
  is in `feature_name_index`, and set
  `target._recipe_parameters = {"type": feature_type, "params": dict(params)}`.
  (For a domain fault the factory returns an `UnconformityFeature`; the
  model feature is `target`.)
- `GeologicalModel.add_fold_to_feature`: set
  `folded_feature._recipe_source = {"op": "fold", "original": feature,
  "fold_frame": fold_frame.name, "settings": dict(kwargs)}`.
  `GeologicalModel.convert_feature_to_structural_frame`: set
  `frame._recipe_source = {"op": "frame", "original": feature,
  "settings": dict(kwargs)}`.
- `GeologicalModel.__init__`: `self._explicit_relations = False`. Code reads
  it with `getattr(model, "_explicit_relations", False)` (old pickles).
- `FeatureRelationshipManager.explicit_relations(model)`: a context manager
  that sets `model._explicit_relations = True` and restores the old value.
  When it is `True`, these calls do nothing: `add_domain_fault_above` and
  `add_unconformity_above` in `_add_feature`,
  `add_unconformities_above_fault` in `build_fault`, and
  `add_domain_fault_below` in `build_domain_fault`.
- `ModelFeatureFactory.build_fold_frame`, `build_folded_foliation`,
  `build_folded_fold_frame`, `build_domain_fault`: new keyword argument
  `faults: list[GeologicalFeature | str] | None = None`, passed as
  `model._add_faults(builder, features=faults)`. `None` keeps the present
  behaviour. The stable `create_and_add_*` signatures do not change (the
  argument arrives through `**kwargs`).
- `FaultBuilder`: new attribute `self.geometry_updates: list[dict] = []` in
  `__init__`. Each geometry property setter appends `{<property name>:
  <stored plain value>}` just before it calls `_on_geometry_change`, only
  when `_suspend_rebuild` is false. The property names are
  `fault_normal_vector`, `fault_slip_vector`, `fault_strike_vector`,
  `fault_minor_axis`, `fault_major_axis`, `fault_intermediate_axis`,
  `fault_centre`.
- `FoldedFeatureBuilder.set_fold_axis` and `set_fold_limb_rotation` pass
  `calculate_wavelength=kwargs.get("axis_calculate_wavelength", True)` and
  `kwargs.get("limb_calculate_wavelength", True)` in the `fit` params. The
  default is the present behaviour.
- `tests/fault_evaluation/models.py`: the `faulted_fold` model passes
  `limb_calculate_wavelength=recipe["calculate_wavelength"]` to
  `create_and_add_folded_foliation` and removes the hand fit. The stored
  `fields.npz` does not change (the fit is the same call).

### D8. Loader

New file `LoopStructural/modelling/core/_recipe_loader.py`:

```python
def build_order(recipe: RecipeV2) -> list[str]: ...
def model_from_recipe(
    model_class: type[GeologicalModel], recipe: dict,
    base_path: str | pathlib.Path | None = None,
) -> GeologicalModel: ...
```

New method in `_model_relationships.py`:

```python
@staticmethod
def add_explicit_unconformity(
    model: GeologicalModel, feature: GeologicalFeature, value: float, onlap: bool
) -> UnconformityFeature: ...
```

It does what the first lines of `add_unconformity` and
`add_onlap_unconformity` do, and nothing more. Erosional:
`uc = UnconformityFeature(feature, value)`; `feature.add_region(uc.inverse())`;
`model._add_feature(uc)`; return `uc`. Onlap:
`uc = UnconformityFeature(feature, value, False, onlap=True)`;
`feature.add_region(uc.inverse())`; `model._add_feature(uc.inverse())`;
return the added object.

`build_order` (the relations model; the native core uses the same rules):

1. Names in `features` are unique. Every name in `faults`, `fold_frame`,
   `fold.fold_frame`, `abuts[].fault`, `splays`, `cut_by[].feature`,
   `regions[].feature` and `unconformities[].feature` exists, and has a
   correct kind: `faults`, `abuts` and `splays` name `fault` entries;
   `fold_frame` names a `fold_frame` or `folded_fold_frame` entry. Else
   `RecipeError` with the place, for example
   `model.features[3] (strati).faults[0]: 'fault_9' is not a fault of the recipe`.
2. Build edges (A needs B): `faults`, `fold_frame`, `fold.fold_frame`,
   `abuts[].fault`, `splays`. Region edges: `cut_by[].feature`,
   `regions[].feature`.
3. A cycle in build edges plus region edges is a `RecipeError` that names
   the cycle: `cycle of relations: a -> b -> a`.
4. The order is Kahn's algorithm on the build edges only. When more than
   one entry is ready, take the entry with the smallest index in
   `features`. So a file in a valid order gives the same order again.

`model_from_recipe`:

1. `version` 1 goes to the version 1 path (D9). A `version` above 2 is a
   `RecipeError`: "recipe version 3 is newer than the supported version 2".
   A missing or other version is a `RecipeError`.
2. `r = validate_recipe(recipe)`; `order = build_order(r)`.
3. `model = model_class(BoundingBox.from_dict(box))`; set
   `position_tolerance`; set `model.data`; set the column with
   `StratigraphicColumn.from_dict({"elements": ...})` without the unit
   values, then set `min_value` and `max_value` of each unit in order, then
   `group_mapping`.
4. In `FeatureRelationshipManager.explicit_relations(model)`, for each
   name in `order`:
   - call `model.create_and_add_feature(kind, name, **settings,
     faults=list(reversed(entry.faults)), ...)` with `data` (the data
     source frame, if any), `fold_frame=model[entry.fold_frame]`, and for
     a fault `displacement` and `faultfunction` (`"BaseFault"`,
     `"BaseFault3D"` or the made `FaultDisplacement`). `settings` is
     `entry.settings.model_dump(exclude_unset=True)`; profile type names
     become `FoldRotationType[name]`.
   - if the result is `None`, raise `RecipeError` (OP2).
   - fault: set `fault.steps`; for each abut,
     `fault.add_abutting_fault(model[host], positive=(side == 1))`; for
     each splay, `fault.splay[host] = fault.builder.add_splay(model[host])`;
     apply `geometry_updates` in order.
   - `fold` block: `model.add_fold_to_feature(...)`. `frame` block:
     `model.convert_feature_to_structural_frame(...)`.
   - then add each unconformity whose `feature` is this name, in file
     order, with `add_explicit_unconformity`.
5. After all features exist: for each feature entry in file order, apply
   its `cut_by` and then its `regions`.
6. Return the model. It is not built (`update()` builds it).

### D9. Writer, version 1 and the serializer

New file `LoopStructural/modelling/core/_recipe_writer.py`:

```python
def model_to_recipe(
    model: GeologicalModel, data_reference: str | pathlib.Path | None = None
) -> dict: ...
```

1. `model.dtm` is not `None`: `RecipeError("model.dtm: a topography
   function has no recipe form")`.
2. Header, `bounding_box` (`to_dict()`), column (D2), `data_source`
   (reference with `str(data_reference)`, inline `to_dict(orient="split")`,
   or null for empty data), `position_tolerance`.
3. For each feature in `model.features` order: an `UNCONFORMITY` or
   `ONLAPUNCONFORMITY` feature becomes an unconformity entry with
   `feature=f.parent.name`, `value=float(f.value)`. Any other feature
   becomes a feature entry:
   - `src = getattr(f, "_recipe_source", None)`; `base = src["original"]`
     if `src` else `f`. `params = getattr(base, "_recipe_parameters",
     None)`. If `params` is `None` or its `type` is not a kind of D3:
     `RecipeError("features: '<name>' (<class>): <reason>")`, for example
     a `LambdaGeologicalFeature`, an intrusion or a registry type.
   - settings: the creation params in the closed list of the kind. The
     keys `index`, `faults`, `fold_frame`, `data`, `displacement` and
     `faultfunction` are not settings. Aliases: `fault_extent`,
     `fault_influence` and `fault_vectical_radius` become `major_axis`,
     `minor_axis` and `intermediate_axis` when those are `None`. Other
     keys: OP1. For `foliation`, `domain_fault` and `folded_foliation`,
     the values of closed keys (not `nelements`, not `interpolatortype`)
     in `builder.build_arguments` replace the creation values.
   - every value goes through `_plain(value, place)`: numpy scalars and
     arrays become Python numbers and lists, `FoldRotationType` becomes its
     name, a tuple becomes a list; a function or another object is a
     `RecipeError` with the place (FR-013).
   - `faults`: names of `base` builder faults (frame: `builders[0]`).
   - `cut_by`: each `UnconformityFeature` in `f.regions` whose parent is
     not `f` itself, as `{feature, value, keep}`. `regions`: each
     `RegionEverywhere`, `PositiveRegion` or `NegativeRegion` in
     `f.regions` that is not an abut region. Any other region: `RecipeError`.
   - fault: `displacement=float(f.displacement)`, `steps=f.steps`,
     `profile` from `f.faultfunction` (identity with
     `BaseFault.fault_displacement` or `BaseFault3D.fault_displacement`,
     else a `FaultDisplacement` with built-in parts, else `RecipeError`),
     `abuts` from `f.abut` (`PositiveRegion` gives 1, `NegativeRegion`
     gives -1), `splays` from `f.splay` (a region that is not named
     `default_splay_region` is a `RecipeError`), `geometry_updates` from
     `f.builder.geometry_updates`. `f.fault_offset != 0` is a
     `RecipeError`.
   - `fold_frame` from `f.builder.fold.foldframe.name` (folded foliation)
     or `f.fold.foldframe.name` (folded fold frame). `fold` or `frame`
     block from `src`.
4. `validate_recipe(recipe)` (a failure is a bug in the writer). Return the
   dict.

Version 1: move the present `from_recipe_dict` body to
`ModelSerializer._from_recipe_v1(model_class, recipe)` with no change,
except one `warnings.warn(..., UserWarning)` when any entry has
`kind == "fault"`: "version 1 recipes lose fault settings; the fault
'<names>' loads as a foliation; write the recipe again as version 2".
Delete the version 1 writer.

`_model_serializer.py` and `geological_model.py` (provisional API):

| Method | New signature | Behaviour |
|---|---|---|
| `to_recipe_dict` | `(self, data_reference=None)` | `model_to_recipe` (version 2) |
| `from_recipe_dict` | `(cls, recipe, *, base_path=None)` | `model_from_recipe` |
| `to_recipe_json` | `(self, data_reference=None, indent=2)` | `DeprecationWarning`; `json.dumps` of the version 2 dict (OP3) |
| `from_recipe_json` | `(cls, json_str)` | `json.loads`, then `model_from_recipe` |
| `save_recipe` | `(self, filename, data_reference=None, *, solved_fields=False)` | `write_recipe_file`; with `solved_fields=True` also `save_solved_fields(self, solved_fields_path(filename), recipe)` |
| `load_recipe` | `(cls, filename, *, solved_fields=True)` | `read_recipe_file`; `model_from_recipe(..., base_path=Path(filename).parent)`; if `solved_fields` and the file `solved_fields_path(filename)` exists, `load_solved_fields` |

## Components and files

| Component | Files |
|---|---|
| C1 Dependencies | `pyproject.toml`, `conda/meta.yaml`, `requirements.txt` |
| C2 Schema | `LoopStructural/modelling/core/_recipe_schema.py` (new), `LoopStructural/modelling/core/recipe_v2.schema.json` (new, generated) |
| C3 Recipe files and solved fields | `LoopStructural/modelling/core/_recipe_io.py` (new) |
| C4 Hooks | `LoopStructural/modelling/core/geological_model.py`, `LoopStructural/modelling/core/_model_feature_factory.py`, `LoopStructural/modelling/core/_model_relationships.py`, `LoopStructural/modelling/features/builders/_fault_builder.py`, `LoopStructural/modelling/features/builders/_folded_feature_builder.py` |
| C5 Writer | `LoopStructural/modelling/core/_recipe_writer.py` (new) |
| C6 Loader | `LoopStructural/modelling/core/_recipe_loader.py` (new) |
| C7 Serializer and API | `LoopStructural/modelling/core/_model_serializer.py`, `LoopStructural/modelling/core/geological_model.py` |
| C8 Tests | `tests/unit/modelling/data/recipe_v1/` (new: `inline.json`, `reference.json`, `reference.csv`, `features_and_faults.json`, `fault.json`), `tests/unit/modelling/test_recipe_v1.py`, `tests/unit/modelling/test_recipe_io.py`, `tests/unit/modelling/test_recipe_schema.py`, `tests/unit/modelling/test_recipe_hooks.py`, `tests/unit/modelling/test_recipe_writer.py`, `tests/unit/modelling/test_recipe_loader.py`, `tests/unit/modelling/test_recipe_settings.py`, `tests/unit/modelling/test_recipe_solved_fields.py`, `tests/unit/modelling/test_geological_model.py`, `tests/fault_evaluation/models.py`, `tests/fault_evaluation/test_recipes.py`, `tests/integration/recipe_examples.py`, `tests/integration/test_recipe_examples.py` |
| C9 Docs | `API.md`, `ROADMAP.md` |

### Files

- `pyproject.toml`
- `conda/meta.yaml`
- `requirements.txt`
- `LoopStructural/modelling/core/_recipe_schema.py`
- `LoopStructural/modelling/core/recipe_v2.schema.json`
- `LoopStructural/modelling/core/_recipe_io.py`
- `LoopStructural/modelling/core/_recipe_writer.py`
- `LoopStructural/modelling/core/_recipe_loader.py`
- `LoopStructural/modelling/core/_model_serializer.py`
- `LoopStructural/modelling/core/geological_model.py`
- `LoopStructural/modelling/core/_model_feature_factory.py`
- `LoopStructural/modelling/core/_model_relationships.py`
- `LoopStructural/modelling/features/builders/_fault_builder.py`
- `LoopStructural/modelling/features/builders/_folded_feature_builder.py`
- `tests/unit/modelling/data/recipe_v1/`
- `tests/unit/modelling/test_recipe_v1.py`
- `tests/unit/modelling/test_recipe_io.py`
- `tests/unit/modelling/test_recipe_schema.py`
- `tests/unit/modelling/test_recipe_hooks.py`
- `tests/unit/modelling/test_recipe_writer.py`
- `tests/unit/modelling/test_recipe_loader.py`
- `tests/unit/modelling/test_recipe_settings.py`
- `tests/unit/modelling/test_recipe_solved_fields.py`
- `tests/unit/modelling/test_geological_model.py`
- `tests/fault_evaluation/models.py`
- `tests/fault_evaluation/test_recipes.py`
- `tests/integration/recipe_examples.py`
- `tests/integration/test_recipe_examples.py`
- `API.md`
- `ROADMAP.md`

## Tests

- **Round-trip comparison** (stories 1 and 3, SC-001, SC-003). A helper
  `compare_models(a, b, rtol_box=1e-8)` in
  `tests/integration/recipe_examples.py` evaluates
  `evaluate_feature_value` of every feature (each frame coordinate) and
  `evaluate_model` on a 20 × 20 × 20 grid of cell centres in the box. The
  NaN positions are equal, and the largest absolute difference is at most
  `1e-8 × max(maximum - origin)`. The test of `tests/fault_evaluation/`
  imports it.
- **Example cases** (SC-001): `tests/integration/recipe_examples.py` has one
  function for each model that an example of spec 008 FR-001 makes (the
  model code copied from the example, with no plots and no viewer). An
  example that makes more than one model gives one function for each
  model. A dataset loader that needs a missing optional package uses
  `pytest.importorskip`. Each case runs the three scenarios of story 1:
  (1) script model built, `save_recipe(..., solved_fields=True)`,
  `load_recipe`, solve count 0, compare; (2) `load_recipe(...,
  solved_fields=False)`, `update()`, compare; (3) write the loaded model
  again, the YAML text is equal. A case where two script builds in one
  process differ by more than the tolerance goes in
  `NONDETERMINISTIC_CASES` with the measured difference; it runs scenarios
  1 and 3 only, until spec 008 adds the re-solve tier.
- **Solve count** (SC-008): patch `solve_system` of
  `loop_interpolation.DiscreteInterpolator` and `fit` of
  `BaseFoldRotationAngleProfile` with a counter; the count is 0 after the
  load and one evaluation.
- **Floats** (SC-007): 1000 floats from `numpy.random.default_rng(12)`
  (uniform, log-uniform from 1e-300 to 1e300, both signs, `1e-08`, `0.0`,
  `-0.0`, the smallest subnormal, `inf`, `-inf`) written with
  `dump_recipe_yaml` and read with `parse_recipe_text` are equal bit for
  bit (`struct.pack("<d", x)`); NaN reads as NaN.

## Test commands

```text
pytest tests/unit/modelling -k recipe -q
pytest tests/unit/modelling/test_geological_model.py -q
pytest tests/fault_evaluation/test_recipes.py -q
pytest tests/integration/test_recipe_examples.py -q
pytest tests/unit/test_public_api_contract.py tests/unit/test_stable_api_surface.py -q
ruff check LoopStructural packages
pytest
```

## Requirement coverage

| Requirement | Planned work |
|---|---|
| FR-001 | D3 (foliation, SCALAR, `data_source`), D8, D9; SC-004 test of a foliation setting |
| FR-002 | D3 (fault, FAULT settings, `profile`, `steps`, `geometry_updates`), D7 (geometry updates), domain fault kind |
| FR-003 | D3 (`faults`, `cut_by`, `abuts`, `splays`, `fold_frame`, `fold`), D4, D8 rule 1 |
| FR-004 | D4, D3 cut entries, D8 `add_explicit_unconformity` |
| FR-005 | D3 (fold_frame, folded_foliation, folded_fold_frame, `fold` block, FOLD settings), D7 (`*_calculate_wavelength`, `_recipe_source`) |
| FR-006 | D3 `frame` block (the only way to make a plain structural frame), fold frames as frames |
| FR-007 | D2 (column with `group_mapping` and unit values; box with local origin and rotation), D3 region entries |
| FR-008 | D8 `build_order` (Kahn on build edges, cycle check on all edges) |
| FR-009 | D3 closed lists, D5 `extra="forbid"` and the place in each message |
| FR-010 | D5 `recipe_v2.schema.json`, `validate_recipe` on every load |
| FR-011 | D9 `_plain` and `validate_recipe` on write |
| FR-012 | C8 `tests/unit/modelling/data/recipe_v1/` written with the present code first; D9 version 1 path with one warning |
| FR-013 | D9 errors (dtm, non-built-in features, functions, unknown regions, splay functions, fault offset) |
| FR-014 | D1 ruamel.yaml (YAML 1.2), D6 readers and writers, D9 deprecations (OP3) |
| FR-015 | D6 solved-field file, `save_recipe(..., solved_fields=True)`, `load_recipe` |
| FR-016 | D7 change of `models.py` (`faulted_fold`), `tests/fault_evaluation/test_recipes.py` for the 20 models |
| SC-001 | `tests/integration/test_recipe_examples.py` |
| SC-002 | `tests/unit/modelling/test_recipe_v1.py` |
| SC-003 | `tests/fault_evaluation/test_recipes.py` |
| SC-004 | `tests/unit/modelling/test_recipe_settings.py` (one test for each of FR-001 to FR-007) |
| SC-005 | `tests/unit/modelling/test_recipe_loader.py` and `test_recipe_writer.py` error tests |
| SC-006 | `tests/unit/modelling/test_recipe_schema.py` and the validation of every recipe in the SC-001 and SC-003 tests |
| SC-007 | `tests/unit/modelling/test_recipe_io.py` |
| SC-008 | `tests/unit/modelling/test_recipe_solved_fields.py`, scenario 1 of SC-001 and SC-003 |

No gap.

## Risks

- **Region list aliasing.** `StructuralFrame.add_region` sets the region
  list of each coordinate to the frame list. So the abut region in
  `fault[0].regions` is lost when a cut is added later. The loader adds
  abuts when the fault is made and cuts at the end. A script that cuts a
  fault before it adds an abut gives another region list. The SC-001 and
  SC-003 round-trip tests find such a case; this plan does not change the
  present behaviour.
- **Data changed after a feature is made.** The recipe keeps the last
  `model.data`. A script that changes `model.data` after it makes a
  feature gives another model. The round-trip tests find this.
- **Run time.** The example tests build models of up to 50 000 elements
  three times (OP7).

## Handover

Spec 008 (build cases are recipes) and specs 009 to 011 (the native model
core reads recipes) plan against this section.

**Document.** YAML 1.2 (JSON is also valid YAML 1.2). Header
`schema: LoopStructural.GeologicalModelRecipe`, `version: 2`. The sections,
feature kinds, settings lists, relation lists, profile entries, cut and
region entries are in D2 to D4. The JSON Schema is the packaged file
`LoopStructural/modelling/core/recipe_v2.schema.json`. Every map is closed
(`additionalProperties: false`). A number keeps its integer or float type.
A relative data path is relative to the recipe folder.

**Python functions** (all in `LoopStructural.modelling.core`):

```python
GeologicalModel.save_recipe(filename, data_reference=None, *, solved_fields=False) -> None
GeologicalModel.load_recipe(filename, *, solved_fields=True) -> GeologicalModel
GeologicalModel.to_recipe_dict(data_reference=None) -> dict
GeologicalModel.from_recipe_dict(recipe, *, base_path=None) -> GeologicalModel
_recipe_schema.validate_recipe(data: dict) -> RecipeV2          # raises RecipeError
_recipe_schema.recipe_json_schema() -> dict
_recipe_schema.RecipeError(ValueError)
_recipe_io.dump_recipe_yaml(recipe: dict) -> str
_recipe_io.parse_recipe_text(text: str, *, json_format: bool) -> dict
_recipe_io.read_recipe_file(path) -> dict
_recipe_io.write_recipe_file(recipe: dict, path) -> None
_recipe_io.recipe_digest(recipe: dict) -> str
_recipe_io.solved_fields_path(recipe_path) -> pathlib.Path     # <stem>.fields.npz
_recipe_io.save_solved_fields(model, path, recipe: dict) -> None
_recipe_io.load_solved_fields(model, path, recipe: dict) -> None
_recipe_loader.build_order(recipe: RecipeV2) -> list[str]
_recipe_loader.model_from_recipe(model_class, recipe: dict, base_path=None) -> GeologicalModel
_recipe_writer.model_to_recipe(model, data_reference=None) -> dict
```

A loaded model is not built. `model.update()` builds it. A model loaded
with its solved-field file is built and runs no solve and no profile fit.

**Solved-field file.** `<recipe stem>.fields.npz` next to the recipe;
format in D6 (`LoopStructural.SolvedFields`, version 1). It is valid only
for the recipe whose `recipe_digest` it records, and only for supports that
are subclasses of `BaseStructuredSupport`.

**Relations and build order.** The relations are the explicit lists of D3
and D4: `faults` (restore order, youngest first; it is the order of
`builder.faults`), `fold_frame`, `fold.fold_frame`, `abuts`, `splays` (build
edges), `cut_by`, `regions` (region edges), and `unconformities[].feature`.
A cycle over all edges is an error. The build order is Kahn's algorithm on
the build edges, with the smallest file index first among the ready
entries. Each unconformity comes directly after its base feature. Cuts and
regions are applied after all features exist, in file order. Nothing
depends on the order of the features in the file, except this tie rule
for the order of `model.features`.
