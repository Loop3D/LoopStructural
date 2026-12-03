# Implementation plan: Golden suite for model builds

**Feature**: `008-model-golden-suite`
**Date**: 2026-12-02
**Spec**: [spec.md](spec.md)

<!-- A plan says HOW. Write in ASD-STE100 Simplified Technical English. -->

## Open points

Each open point has a default. The tasks use the default. No open point
blocks a task. The maintainer can change a default before the task starts.

| Id | Question | Default (used by the tasks) | Tasks that use it |
|---|---|---|---|
| OP1 | C-003: the generating geometry of the Laurent et al. (2016) refolded fold. The package has only the sampled data (`LoopStructural/datasets/data/refolded_fold.csv`, `refolded_bb.txt`). The git history has no generator and no truth surface (commit `8542fefe` removed only value data). | Use the fallback of C-003: the analytic case `an_fold` is a cylindrical fold `z = z0 + A sin(2 pi x / L)`, wavelength `L = 500`, amplitude `A = 50`, fold axis `(0, 1, 0)` (horizontal, along y), box `[0, 0, 0]` to `[1000, 1000, 500]`. Measure: the depth error of each horizon on 20 x 20 vertical lines in the inner 80 % of the box. When the maintainer gives the geometry, add a case `an_refolded_laurent2016` with the same check function. | T011 |
| OP2 | FR-005 gives a measure for each analytic case but no tolerance (story 2 says "the tolerance of FR-005"). Spec gap. | Box size `s = 1000` for all analytic cases. Flat layers: depth error <= `1e-3 s`. Dipping plane: dip and dip direction error <= 0.5 degrees. Fault throw: error of the throw <= `1e-3 s`. Fault tip: offset beyond the tip <= `1e-3 s`, and depth error <= `1e-3 s`. Erosional unconformity: 0 cells with a wrong group, outside a band of `1e-3 s` at the unconformity. Fold: depth error <= `5e-3 s` (10 % of the amplitude). If a case fails with these values on master, do not change the tolerance: stop and report (the model is not correct, or the default is wrong). The user decided two wider tolerances: fault throw 2.5 m and fold 25 m. The measured errors are in `measurements.md`, "Analytic model accuracy limits". | T010, T011 |
| OP3 | FR-004 gives the misfit floor as `1e-3 x box size`. This is a length. It applies to the value misfit, not to the orientation misfit (an angle). Spec gap. | The value misfit is a distance (D4). The orientation misfit is an angle in degrees. Its re-solve floor is `degrees(arctan(1e-3)) = 0.0573` degrees (the angle of a slope of `1e-3`). | T005 |
| OP4 | C-002 gives no re-solve tolerance for the fault displacement and the NaN points. | Fault displacement: largest difference <= `1e-3 x box size` (as the surface distance). NaN points: 0 differences after the boundary rule of OP5. | T005 |
| OP5 | Spec edge cases: ids and NaN points can differ only "within the value tolerance" of a boundary or an edge. On a grid this is not measurable directly. | Boundary rule: a grid cell is excused if, in the grid of engine A, one of its 6 neighbour cells has a different id (for ids) or a different NaN state (for NaN points). Same-field tier: ids and NaN use this rule, with 0 other differences. Re-solve tier: NaN uses this rule; ids use the 99.5 % agreement of C-002 on all cells. | T005 |
| OP6 | FR-010: which cases run in the default `pytest`. | All example cases and the round-trip tests of spec 012 (`tests/integration/test_recipe_examples.py`, 012 OP7) have the marker `golden_slow`. The default run deselects them. The 6 analytic cases and the unit tests stay in the default run. A separate CI job runs `golden_slow`. | T002, T015, T017 |
| OP7 | A stored reference (story 1) cannot always hold the solved fields: the solved-field file of spec 012 accepts only `BaseStructuredSupport` supports, and `examples/2_fold/plot_3_p2_fold.py` uses P2. | A stored reference holds the measured results (`reference.npz`, D4), not the fields. Against a stored reference, the surface distance is one way (vertices of the reference, evaluated in the new model). Between two live engines it is both ways. The same-field tier makes its solved fields in a temporary folder at run time (D6). | T005, T009 |
| OP8 | FR-012 "the computer". A host name in a committed file can be personal. | Record the CPU model, the machine type and the operating system, not the host name (D7). | T013 |
| OP9 | SC-006: how a pull request "says why". | A line in the pull request body that starts with `Golden-reference-reason:` and has text after it. The regenerate command also stores its required `--reason` text in each `reference.json`. | T013, T017 |
| OP10 | SC-004: a case may not fail when its regularisation changes by a factor of 10 (dense data). | The test does not skip such a case. If it does not fail, stop and report the case and its measures. The maintainer decides. | T015 |

## Answers

(empty)

## Summary

Add a build-level golden suite in a new test package `tests/model_golden/`.
A build case is a version 2 recipe of spec 012 (`recipe.yaml`) and its data
(`data.csv`). The cases come from the example model functions of spec 012
(`tests/integration/recipe_examples.py`) and from 6 analytic models. An
explicit command writes the cases and their reference results. A
comparison function builds a case with two named engines and gives one
machine-readable report with one record for each case and measure, with a
same-field tier and a re-solve tier. A stage spec (009 to 011) lists its
required cases in a stage file. A new CI workflow runs the example gallery
without a display, runs the slow cases, and checks that a pull request that
changes a reference gives a reason.

## Technical context

- Spec 012 (merged before this spec) gives: `GeologicalModel.save_recipe`,
  `load_recipe(filename, *, solved_fields=True)`, `to_recipe_dict(data_reference=None)`,
  `_recipe_io.read_recipe_file`, `write_recipe_file`, `parse_recipe_text`,
  `recipe_digest`, `solved_fields_path`, `save_solved_fields`,
  `_recipe_schema.validate_recipe`, `RecipeError`. A loaded model is not
  built; `model.update()` builds it. A relative data path in a recipe is
  relative to the recipe folder. Every feature entry has a `settings` map;
  `solver` and `regularisation` are keys of the SCALAR, FRAME and FAULT
  lists. Spec 012 also adds `tests/integration/recipe_examples.py`: one
  function for each model that an example of FR-001 makes, and
  `compare_models(a, b, rtol_box=1e-8)`.
- `tests/fault_evaluation/regenerate.py` (spec 003) is the pattern for an
  explicit reference command: validate by default, write only with
  `--write`, store provenance in a JSON manifest.
- `packages/loop_interpolation/tests/golden/` has analytic truths for
  interpolators (no faults, no model). Its README says that the fold
  amplitude is damped (finding F3). This is a risk for the fold tolerance
  (OP2).
- `solver="native"` exists. `loop_interpolation._native.check_supported`
  raises `NotImplementedError` for a setting that the core cannot do (for
  example an interpolator class other than plain finite differences). The
  native core is optional (`pip install .[native]`, or `maturin develop`
  as in `.github/workflows/native.yml`).
- The default solver of a feature builder is `cg`
  (`_geological_feature_builder.py`). The default `regularisation` is `1.0`.
- `GeologicalFeature.get_data()` returns `ValuePoints` (`locations`,
  `values`) and `VectorPoints` (`locations`, `vectors`), in world
  coordinates. `FaultSegment.evaluate_displacement(points)` gives the
  displacement magnitude. `GeologicalModel.evaluate_model(xyz)` gives unit
  ids (`-1` if none).
- Inequality data are the data columns `l`, `u` (`inequality_name()`) and
  `pair_id` (`pairs_name()`) in `LoopStructural/utils/helper.py`.
- `scikit-image` is a dependency of `LoopStructural`
  (`skimage.measure.marching_cubes`).
- CI: `tester.yml` runs `pytest` on each pull request (conda install, then
  `pip install .`). `documentation.yml` runs the gallery through
  sphinx-gallery on `workflow_dispatch` only, with `vtk-osmesa` and
  `PYVISTA_OFF_SCREEN`. `pyproject.toml` has `addopts =
  "--import-mode=importlib"`, `testpaths = ["tests"]`, `pythonpath = ["."]`
  and no markers.
- Examples with more than one model: `1_basic/plot_7`, `2_fold/plot_1`,
  `3_fault/plot_1`, `3_fault/plot_3`, `4_advanced/plot_1`,
  `4_advanced/plot_3`. `2_fold/plot_2` uses `solver="lu"`. `2_fold/plot_3`
  uses `P2Fold`. `2_fold/plot_1` and `3_fault/plot_3`, `plot_4` use `PLI`.
- New names are free: `model_golden`, `golden_slow`, `example_gallery`,
  `compare_engines`, `NotSupported`, `register_engine`, `CaseResult`,
  `BuildCase`, `cases_without_tags`, `reference_reason`
  (`git grep -n -w`, outside `specs/`). The name `select_cases` is used by
  `benchmarks/fault_evaluation/run.py`, so this plan does not use it.
- The spec has no `arch-impact` block, so the planner read the depends
  list from the spec text (spec 012).

## Constitution check

| Rule | Result | How the plan agrees |
|---|---|---|
| Merge gate: `pytest` and `ruff check LoopStructural packages` pass | Pass | Every task has a `pytest` command. T019 runs both gates. |
| Numpy-style docstrings (`D`) and type hints (`ANN`) for new code | Pass | All new modules in `tests/model_golden/` have numpy docstrings and full type hints. Ruff checks `LoopStructural packages` only, but the tasks still ask for them. |
| Lint target py39 | Pass | Dataclasses use `typing.Optional`, `Dict`, `List`, `Tuple`. No `X | None` at run time; modules use `from __future__ import annotations`. |
| `ROADMAP.md` is the architecture reference; update it when a decision changes | Pass | T019 records that the gallery runs in CI on each pull request, and that the spec 008 report is the gate of stages 009 to 011. |
| Stages ship independently testable and reversible | Pass | Only tests, CI and `pyproject.toml` change. No library code changes. |
| Public `GeologicalModel` API is a hard boundary | Pass | No library change. |
| QGIS plugin stays separate | Pass | Not touched. |
| Specs live in `specs/NNN-name/` | Pass | This file. |
| Release-please per-package paths | Pass | No new package. `tests/model_golden/` is not shipped. |
| Principle VII (no feature that the spec does not need) | Pass | No performance tests, no change to the spec 003 golden tests, no intrusion cases, no stage files for 009 to 011 (the stage specs write them). |

## Design

### D1. Package layout

```text
tests/model_golden/
  __init__.py
  README.md                 # how to run, compare, regenerate (FR-009)
  cases.py                  # case list, tags, stage files (FR-001, FR-011)
  engines.py                # engine registry (story 3)
  measures.py               # grid, capture, records, tiers (FR-003, FR-004)
  compare.py                # compare_engines, Report, CLI (FR-006, FR-007)
  analytic.py               # 6 analytic models and their checks (FR-005)
  regenerate.py             # explicit reference command (FR-009, FR-012)
  reference_reason.py       # CI check of the reason (SC-006)
  cases/<case id>/          # generated by regenerate.py
    recipe.yaml             # recipe version 2 (spec 012), data_source: {kind: reference, path: data.csv}
    data.csv
    reference.npz           # CaseResult of the reference build (D4)
    reference.json          # provenance and summary (D7)
  stages/<stage>.yaml       # written by specs 009 to 011 (D8), none in this spec
  test_measures.py
  test_cases.py
  test_engines.py
  test_compare.py
  test_analytic.py          # default run (SC-002)
  test_regenerate.py
  test_reference_reason.py
  test_example_cases.py     # golden_slow (SC-001)
  test_regularisation_sensitivity.py  # golden_slow (SC-004)
tests/examples/
  __init__.py
  test_example_gallery.py   # example_gallery (FR-008, SC-005)
```

All modules start with `from __future__ import annotations`. Import
`GeologicalModel` from `LoopStructural`, and the recipe functions from
`LoopStructural.modelling.core._recipe_io` and `_recipe_schema`.

### D2. Build cases (`cases.py`)

```python
CASES_DIR: Path = Path(__file__).parent / "cases"
STAGES_DIR: Path = Path(__file__).parent / "stages"
TAGS: tuple[str, ...] = ("fold", "p1", "p2", "fault", "splay", "unconformity", "region", "inequality")

@dataclass(frozen=True)
class BuildCase:
    case_id: str
    source: str        # "examples/1_basic/plot_4_multiple_groups.py" or "analytic"
    function: str      # function name in tests.integration.recipe_examples, or in analytic.MODELS
    slow: bool         # True: marker golden_slow
    @property
    def directory(self) -> Path: ...      # CASES_DIR / case_id
    @property
    def recipe_path(self) -> Path: ...    # directory / "recipe.yaml"

EXAMPLE_CASES: dict[str, BuildCase]   # "ex_<function>" -> BuildCase(slow=True)
ANALYTIC_CASES: dict[str, BuildCase]  # an_flat_layers, an_dipping_plane, an_fault_throw,
                                      # an_fault_tip, an_erosional_unconformity, an_fold (slow=False)

def all_cases() -> dict[str, BuildCase]: ...           # EXAMPLE_CASES | ANALYTIC_CASES, sorted by id
def get_case(case_id: str) -> BuildCase: ...           # KeyError that lists the known ids
def case_tags(case: BuildCase) -> frozenset[str]: ...
def cases_without_tags(exclude: Iterable[str]) -> list[str]: ...  # sorted ids
def load_stage(stage: str) -> StageList: ...

@dataclass(frozen=True)
class StageList:
    stage: str
    exclude_tags: tuple[str, ...]
    cases: tuple[str, ...]
```

Case ids: `ex_` + the function name in `tests/integration/recipe_examples.py`
(one case for each function); `an_` + the analytic name. Each
`EXAMPLE_CASES` entry has the example path in `source`. A test checks that
every example of FR-001 is the `source` of at least one case, and that no
case has another example as source.

`case_tags` reads `recipe.yaml` with `read_recipe_file` and `data.csv` with
`pandas.read_csv`:

- `fold`: a feature with `kind` `fold_frame`, `folded_foliation` or
  `folded_fold_frame`, or a `fold` block;
- `p1`: a `settings.interpolatortype` in `PLI`, `P1`, `P1_CN`, `DFI`;
- `p2`: a `settings.interpolatortype` in `P2`, `P2Fold`;
- `fault`: a feature with `kind` `fault` or `domain_fault`;
- `splay`: a fault entry with a non-empty `splays`;
- `unconformity`: a non-empty `model.unconformities`;
- `region`: a feature entry with a non-empty `regions`;
- `inequality`: a row of `data.csv` with all of `l`, `u` finite, or a finite
  `pair_id` (columns that do not exist count as absent).

A recipe cannot hold a Python-function feature or an intrusion (spec 012
FR-013), so no tag is necessary for them.

### D3. Engines (`engines.py`)

```python
REFERENCE_ENGINE: str = "reference"   # the stored reference results, not a live engine

class NotSupported(Exception):
    """The engine cannot build this case. str(exc) is the reason."""

@dataclass(frozen=True)
class Engine:
    name: str
    build: Callable[[Path, bool], GeologicalModel]
    # build(recipe_path, solved_fields) returns a built model.
    # solved_fields=True: load the <stem>.fields.npz next to the recipe, no solve.
    # solved_fields=False: load the recipe and call model.update().

ENGINES: dict[str, Engine]

def recipe_engine(name: str, solver: Optional[str] = None) -> Engine: ...
def register_engine(engine: Engine) -> None: ...  # ValueError if the name exists or is "reference"
def get_engine(name: str) -> Engine: ...          # KeyError that lists the names
def engine_names() -> list[str]: ...
```

Built-in engines, made with `recipe_engine`:

| Name | Solver | Use |
|---|---|---|
| `python` | as written in the recipe | reference builds, story 1 |
| `python-cg` | `cg` for every feature | SC-003 side A |
| `python-native-solver` | `native` for every feature | SC-003 side B |

`recipe_engine(name, solver).build(path, solved_fields)`:

1. If `solved_fields` is `True`: the file `solved_fields_path(path)` must
   exist, else raise `FileNotFoundError`. Return
   `GeologicalModel.load_recipe(path, solved_fields=True)`. The solver is
   not used (the fields are loaded).
2. Else, if `solver` is not `None`: `r = read_recipe_file(path)`; for each
   entry of `r["model"]["features"]`, set
   `entry.setdefault("settings", {})["solver"] = solver`; write
   `path.parent / f"recipe.{name}.yaml"` with `write_recipe_file`; use that
   path. Then `m = GeologicalModel.load_recipe(p, solved_fields=False)`;
   `m.update()`; return `m`.

A stage spec adds its engine (for example a native model) with one
`register_engine(...)` line at the end of `engines.py`.

### D4. Measures (`measures.py`)

Grids (all in world coordinates, cell centres of the model box,
`model.bounding_box.origin` to `maximum`):

```python
GRID_CELLS = (100, 100, 50)          # ids, NaN points, surfaces (FR-003)
VALUE_CELLS = (20, 20, 20)           # values and gradients (same-field tier)
DISPLACEMENT_CELLS = (20, 20, 10)    # fault displacement ("stated points")
MAX_SURFACE_VERTICES = 2000

def cell_centres(model: GeologicalModel, cells: tuple[int, int, int]) -> np.ndarray: ...
```

`cell_centres`: `step = (maximum - origin) / cells`; the centres on axis `a`
are `origin[a] + (arange(cells[a]) + 0.5) * step[a]`;
`np.stack(np.meshgrid(cx, cy, cz, indexing="ij"), -1).reshape(-1, 3)`. A
grid array of shape `cells` is `values.reshape(cells)`.
`box_size = max(maximum - origin)`.

Measured features: `measured_features(model) -> dict[str, object]`. For
each item of `model.features` in order: skip a feature whose `type` is
`FeatureType.UNCONFORMITY` or `FeatureType.ONLAPUNCONFORMITY`. A
`StructuralFrame` (faults and fold frames) gives three entries
`"<name>__0"`, `"<name>__1"`, `"<name>__2"` (`frame[i]`). Any other feature
gives `"<name>"`. Evaluate with `feature.evaluate_value(xyz)` and
`feature.evaluate_gradient(xyz)`.

Surface levels: `surface_levels(model, values) -> dict[str, list[float]]`
(`values`: feature name to grid values of engine A):

- a feature that is a group of the stratigraphic column
  (`model.stratigraphic_column.get_groups()`, group name equal to the
  feature name, as `tests/fault_evaluation/regenerate.py` does): the finite
  `unit.min()` and `unit.max()` of its units;
- `"<fault>__0"` of each fault (`model.faults`): `0.0`;
- each unconformity feature: `float(f.value)` on `f.parent.name`;
- any other feature: the 25 %, 50 % and 75 % quantiles of its finite grid
  values (`np.quantile`).

Sort and remove duplicates. Surface key: `f"{feature}@{level!r}"`.

```python
@dataclass
class CaseResult:
    box_size: float
    ids: np.ndarray                          # int32, shape GRID_CELLS
    nan: Dict[str, np.ndarray]               # feature -> bool, shape GRID_CELLS
    levels: Dict[str, List[float]]           # feature -> surface levels
    surfaces: Dict[str, np.ndarray]          # surface key -> (N, 3) float64, N <= 2000
    misfit: Dict[str, Tuple[float, float]]   # feature -> (value_rms, orientation_mean_deg); NaN if no data
    displacement: Dict[str, np.ndarray]      # fault name -> float64 at DISPLACEMENT_CELLS centres

    def save(self, path: Path) -> None: ...  # np.savez_compressed
    @classmethod
    def load(cls, path: Path) -> CaseResult: ...

def capture(model: GeologicalModel, levels: Optional[Dict[str, List[float]]] = None) -> CaseResult: ...
```

`reference.npz` keys: `box_size` (0-d), `ids`, `nan::<feature>`,
`levels::<feature>` (1-d), `surface::<surface key>`,
`misfit::<feature>` (2 values), `displacement::<fault>`. Load with
`allow_pickle=False`.

`capture(model, levels)`:

1. `ids = model.evaluate_model(grid).astype(np.int32).reshape(GRID_CELLS)`.
2. For each measured feature: grid values; `nan[f] = np.isnan(values)`.
3. `levels = levels or surface_levels(model, values)`.
4. Surfaces: for each level, `skimage.measure.marching_cubes` on the grid
   values with `spacing=step`; NaN cells are filled with
   `level + 1e6 * (finite max - finite min + 1)` first. Shift the vertices
   by `origin + 0.5 * step`. Keep a vertex only if the feature value at the
   vertex is finite and `|f(p) - level| / |grad f(p)| <= 0.01 * min(step)` (changed from 0.5: with 0.5 a faulted model keeps off-surface vertices up to 5 m, and a reference fails against itself).
   If more than 2000 vertices stay, keep
   `np.sort(np.random.default_rng(0).choice(n, 2000, replace=False))`.
5. Misfit of each measured feature, from `feature.get_data()`: value misfit
   is the RMS of `|f(p) - v| / |grad f(p)|` over the `ValuePoints` (a
   distance); orientation misfit is the mean angle in degrees between
   `grad f(p)` and the vector of the normal and gradient `VectorPoints`
   (`degrees(arccos(clip(dot of unit vectors, -1, 1)))`). Skip tangent
   `VectorPoints` (read the `name` that `get_data` sets). Skip non-finite
   rows. No rows: `nan`.
6. Displacement: for each fault in `model.faults`,
   `fault.evaluate_displacement(cell_centres(model, DISPLACEMENT_CELLS))`.

Surface distance of vertices `P` at `level` in a live model:
`max(|f(p) - level| / |grad f(p)|)` over `P` where `f(p)` is finite
(NaN vertices are counted by the NaN measure). A zero gradient gives
`inf`.

Records:

```python
@dataclass(frozen=True)
class Record:
    case: str
    tier: str                     # "same-field" | "re-solve"
    measure: str                  # see the table below
    feature: Optional[str]        # feature, surface key, fault or check name; None for case-level
    value_a: Optional[float]
    value_b: Optional[float]
    difference: Optional[float]
    tolerance: Optional[float]
    status: str                   # "pass" | "fail" | "not_supported" | "error"
    reason: Optional[str]
    required: bool

@dataclass(frozen=True)
class TierTolerances:
    position_rel: float                 # x box size: surface distance
    value_rel: Optional[float]          # x box size: values (same-field only)
    gradient_rel: Optional[float]       # x |grad A|: gradients (same-field only)
    id_disagreement: float              # fraction of cells
    excuse_id_boundaries: bool          # OP5 rule for ids
    misfit_factor: Optional[float]      # re-solve: b <= max(factor * a, floor); None: |b - a| <= value_rel * box
    misfit_floor_rel: float             # x box size
    orientation_floor_deg: float
    displacement_rel: float             # x box size

TIERS: Dict[str, TierTolerances] = {
    "same-field": TierTolerances(1e-8, 1e-8, 1e-6, 0.0, True, None, 1e-8, math.degrees(1e-6), 1e-8),
    "re-solve": TierTolerances(1e-3, None, None, 0.005, False, 1.1, 1e-3,
                               math.degrees(math.atan(1e-3)), 1e-3),
}

def compare_results(
    case_id: str, tier: str, a: CaseResult, b: CaseResult,
    model_a: Optional[GeologicalModel], model_b: GeologicalModel, required: bool = False,
) -> List[Record]: ...
```

`b` is captured with `levels=a.levels`. Measures (`s` = `a.box_size`; pass
if `difference <= tolerance`):

| `measure` | `feature` | `value_a`, `value_b` | `difference` | `tolerance` |
|---|---|---|---|---|
| `model_id_agreement` | None | None, agreement fraction | 1 - agreement (excused cells count as equal in same-field) | `id_disagreement` |
| `surface_distance` | surface key | None, None | A vertices in `model_b`; if `model_a` is live, also B vertices in `model_a`; the max | `position_rel * s` |
| `value_misfit` | feature | RMS a, RMS b | re-solve: `b`; same-field: `|b - a|` | re-solve: `max(1.1 a, 1e-3 s)`; same-field: `1e-8 s` |
| `orientation_misfit` | feature | mean a, mean b | as above | re-solve: `max(1.1 a, 0.0573)`; same-field: `degrees(1e-6)` |
| `fault_displacement` | fault | None, None | max abs difference | `displacement_rel * s` |
| `nan_points` | feature | None, None | count of differing cells not excused by OP5 | `0` |
| `value` (same-field only) | feature | None, None | max abs difference at `VALUE_CELLS` | `1e-8 s` |
| `gradient` (same-field only) | feature | None, None | max `|gA - gB| / |gA|` at `VALUE_CELLS` (skip `|gA| == 0`) | `1e-6` |

A feature or fault that is in `a` and not in `b` gives a `fail` record with
reason `"missing in engine B"`. A misfit that is `nan` in both is not
recorded. `value` and `gradient` need `model_a`; they are not recorded
against a stored reference.

### D5. Analytic cases (`analytic.py`)

```python
BOX_ORIGIN = (0.0, 0.0, 0.0)
BOX_MAXIMUM = (1000.0, 1000.0, 500.0)     # box size s = 1000

class AnalyticCheck(NamedTuple):
    name: str
    error: float
    tolerance: float

MODELS: dict[str, Callable[[], GeologicalModel]]   # case name (no "an_") -> function
def make_model(name: str) -> GeologicalModel: ...  # not built
def check(name: str, model: GeologicalModel) -> List[AnalyticCheck]: ...
def horizon_depth(model: GeologicalModel, feature: str, value: float, x: float, y: float) -> float: ...
```

`horizon_depth`: evaluate the feature at 201 points from `z = 0` to `500`
on the line; find the first sign change of `f - value`; then bisection to
`1e-6 m`. No crossing: `nan` (the check fails).

The models use the public `create_and_add_*` API, `nelements` default
unless stated, and exact, noise-free data (no random numbers). Data
columns: `X, Y, Z, val, nx, ny, nz, feature_name` (and `coord` for frames).
Tolerances are OP2. The user decided the throw tolerance of 2.5 m and the fold tolerance of 25 m (measured errors: `measurements.md`, "Analytic model accuracy limits").

| Name | Model | Data | Checks |
|---|---|---|---|
| `flat_layers` | foliation `strati`; column with 5 units, boundaries at 100, 200, 300, 400 | `val = z` on horizons `z = 100, 200, 300, 400`, 5 x 5 points at `x, y in {100, 300, 500, 700, 900}`; normals `(0, 0, 1)` at 5 points on `z = 250` | `depth_<v>`: `|horizon_depth(strati, v, 500, 500) - v|` <= 1.0 |
| `dipping_plane` | foliation `strati` | dip 30, dip direction 120: `n = (sin30 sin120, sin30 cos120, cos30)`, `c = (500, 500, 250)`; `val = n . (p - c)` on `val = -100, 0, 100`, 5 x 5 points (z from the plane, inside the box); normals `n` at 5 points | `dip`, `dip_direction`: from the mean unit gradient at the 20 x 20 x 20 cell centres; `dip = degrees(arccos(nz))`, `dip direction = degrees(arctan2(nx, ny)) mod 360`; error <= 0.5 |
| `fault_throw` | fault `fault`: displacement 100, centre `(500, 500, 250)`, normal fault, dip 60 to the east (normal `(sin60, 0, cos60)`), slip vector `(0.5, 0, -sin60)`, `major_axis 2000`, `minor_axis 1000`, `intermediate_axis 2000`, profile `FaultDisplacement(gx=Composite(Ones(), Zeros()), gy=Ones(), gz=Ones(), scale=1.0)` (block offset of the hanging wall); foliation `strati` with `faults=[fault]` | fault: `val = 0` on the plane, 5 x 5 points in `y, z`, normals at 5 points; `strati`: `val = z` on footwall horizons `z = 150, 250, 350` and hanging-wall horizons `z - 100 sin60`, points at least 50 m from the plane | `throw_<v>`: `|horizon_depth(x=200) - horizon_depth(x=800) - 100 sin60|` <= 1.0 at `y = 500`; `depth_<v>`: `|horizon_depth(x=200) - v|` <= 1.0 |
| `fault_tip` | as `fault_throw`, but `major_axis 300` and profile `gz = smooth_peak` (tip along strike) | footwall horizons everywhere; hanging-wall horizons only where `|y - 500| >= 350` (beyond the tip: not displaced) | `tip_offset_<v>`: `|horizon_depth(x=200, y) - horizon_depth(x=800, y)|` <= 1.0 at `y = 50` and `y = 950`; `tip_depth_<v>`: `|horizon_depth(x=800, y) - v|` <= 1.0 |
| `erosional_unconformity` | foliation `upper` (`val = z`), `add_unconformity(upper, 300)`, then foliation `lower` (dip 20 to the east, `val = n . (p - c)`); column with two groups | values on 3 horizons for each feature, normals at 5 points each | `cut`: fraction of cells of `GRID_CELLS` with `z > 301` and an id that is not of the `upper` group, or `z < 299` and an id that is not of the `lower` group; tolerance 0 |
| `fold` (OP1) | fold frame `s1` (coord 0: `val = x - 500`, normal `(1, 0, 0)`; coord 1: normal `(0, 1, 0)`), folded foliation `s0` (`fold_frame=s1`, `fold_axis=[0, 1, 0]`, `limb_wl=500`, `nelements=20000`) | horizons `z = z0 + 50 sin(2 pi x / 500)` for `z0 = 150, 250, 350`, `val = z0 - 250`, 9 x 5 points (`x` every 100, `y` every 200); normals `(-A k cos(k x), 0, 1)` normalised at the same points | `depth_<z0>`: max over the 20 x 20 lines `x, y in linspace(100, 900, 20)` of `|horizon_depth(s0, z0 - 250, x, y) - (z0 + 50 sin(2 pi x / 500))|` <= 5.0 |

The truth is the generating geometry, not LoopStructural. The sign
convention of the fault (hanging wall down for a normal fault) is the
truth. If the built model moves the hanging wall up, fix the slip vector or
the displacement sign of the data generator, not the check.

### D6. Comparison and report (`compare.py`)

```python
REPORT_SCHEMA: str = "LoopStructural.ModelGoldenReport"
REPORT_VERSION: int = 1

@dataclass
class Report:
    engine_a: str
    engine_b: str
    tier: str
    stage: Optional[str]
    commit: str
    created: str                  # UTC ISO 8601
    records: List[Record]

    @property
    def passed(self) -> bool: ...  # no "fail" or "error"; no "not_supported" with required=True
    def failures(self) -> List[Record]: ...
    def summary(self) -> str: ...  # one line for each failure: "<case> <measure> <feature>: <difference> > <tolerance> (<reason>)"
    def to_dict(self) -> dict: ...
    def write(self, path: Path) -> None: ...   # json.dumps(to_dict(), indent=2, allow_nan=False); nan and inf -> null

def compare_case(
    case: BuildCase, engine_a: str, engine_b: str, tier: str, workdir: Path, required: bool = False,
) -> List[Record]: ...

def compare_engines(
    engine_a: str, engine_b: str, *, tier: str,
    cases: Optional[Sequence[str]] = None, stage: Optional[str] = None,
    workdir: Optional[Path] = None,
) -> Report: ...

def main(argv: Optional[List[str]] = None) -> int: ...
```

`compare_case`:

1. Copy `recipe.yaml` and `data.csv` of the case to `workdir / case_id /`.
2. `same-field` tier: `engine_a` must not be `reference`, else
   `ValueError`. Build the copy with the `python` engine
   (`solved_fields=False`), then
   `save_solved_fields(m, solved_fields_path(copy), read_recipe_file(copy))`.
   A `RecipeError` here (for example a P2 support) gives one
   `not_supported` record (`measure="build"`) with the reason, for the case.
   Then build engine A and engine B with `solved_fields=True`.
3. `re-solve` tier: build each engine with `solved_fields=False`. Engine
   `reference` is not built: `a = CaseResult.load(case.directory /
   "reference.npz")`, `model_a = None`. A missing file gives an `error`
   record.
4. A build that raises `NotSupported`, `NotImplementedError` or
   `ImportError` (also as `__cause__`) gives one `not_supported` record
   (`measure="build"`, `feature=None`, `reason=f"{engine}: {exc}"`); any
   other exception gives an `error` record. In both cases the case has no
   other records, and the comparison continues with the next case.
5. `a = capture(model_a)` (live A); `b = capture(model_b, levels=a.levels)`;
   `compare_results(...)`.
6. An analytic case also gives one `analytic` record for each check: `feature`
   = check name, `value_a` = error of A (live A only), `value_b` = error of
   B, `difference` = the max of the two, `tolerance` = the check tolerance.
7. Each record has `required` set. A `not_supported` record with
   `required=True` makes the report fail.

`compare_engines`: cases default to all cases (`all_cases()`, sorted).
With `stage`, `required = set(load_stage(stage).cases)`; a required id that
is not a case is a `ValueError`. `workdir` default:
`tempfile.mkdtemp(prefix="model_golden_")`. `commit`: `git rev-parse HEAD`
or `"unknown"`.

CLI (`python -m tests.model_golden.compare`):

```text
--engine-a NAME      (default: reference)
--engine-b NAME      (default: python)
--tier {same-field,re-solve}   (default: re-solve)
--case ID            (repeat; default: all cases)
--stage STAGE        (reads tests/model_golden/stages/<STAGE>.yaml)
--report PATH        (default: model_golden_report.json)
```

It prints `Report.summary()` and the count of records by status, writes the
report, and exits `0` if `passed`, else `1`.

Report document (one record for each case and measure, FR-006):

```json
{
  "schema": "LoopStructural.ModelGoldenReport",
  "version": 1,
  "engine_a": "python-cg",
  "engine_b": "python-native-solver",
  "tier": "re-solve",
  "stage": null,
  "commit": "d24fab0b...",
  "created": "2026-12-02T10:00:00Z",
  "passed": false,
  "counts": {"pass": 120, "fail": 1, "not_supported": 3, "error": 0},
  "records": [
    {"case": "an_flat_layers", "tier": "re-solve", "measure": "surface_distance",
     "feature": "strati@100.0", "value_a": null, "value_b": null,
     "difference": 0.0004, "tolerance": 1.0, "status": "pass", "reason": null, "required": false},
    {"case": "ex_refolded_folds", "tier": "re-solve", "measure": "build", "feature": null,
     "value_a": null, "value_b": null, "difference": null, "tolerance": null,
     "status": "not_supported", "reason": "python-native-solver: interpolator class P1Interpolator is not supported",
     "required": false}
  ]
}
```

### D7. References and regeneration (`regenerate.py`)

```python
def write_case(case: BuildCase, reason: str) -> None: ...
def validate_case(case: BuildCase) -> List[str]: ...   # problems; empty list = valid
def provenance() -> dict: ...
def main(argv: Optional[List[str]] = None) -> int: ...
```

CLI: `python -m tests.model_golden.regenerate [--write --reason TEXT] [--case ID ...]`.
Without `--write`, validate and write nothing; exit `1` if a case has a
problem. `--write` without a non-empty `--reason` is an error (exit 2,
argparse). No test and no other module writes into `cases/` (FR-009).

`write_case`:

1. Model: `getattr(tests.integration.recipe_examples, case.function)()`
   for an example case (import it as spec 012's
   `tests/integration/test_recipe_examples.py` does), or
   `analytic.make_model(name)`.
2. Write `data.csv` with `model.data.to_csv(path, index=False)` and
   `recipe.yaml` with
   `write_recipe_file(model.to_recipe_dict(data_reference="data.csv"), path)`.
3. Build the written recipe with the `python` engine
   (`solved_fields=False`). So the reference is the build of the stored
   recipe, not of the script.
4. `capture(model).save(directory / "reference.npz")`.
5. Write `reference.json`
   (`json.dumps(..., indent=2, sort_keys=True) + "\n"`):

```json
{
  "schema": "LoopStructural.ModelGoldenReference",
  "version": 1,
  "case": "an_flat_layers",
  "source": "analytic",
  "reason": "initial references (spec 008)",
  "engine": "python",
  "recipe_sha256": "<recipe_digest(read_recipe_file(recipe.yaml))>",
  "data_sha256": "<sha256 of data.csv bytes>",
  "reference_sha256": "<sha256 of reference.npz bytes>",
  "box_size": 1000.0,
  "tags": ["..."],
  "provenance": {
    "commit": "<git rev-parse HEAD>",
    "dirty": false,
    "computer": {"cpu": "<model name from /proc/cpuinfo, else platform.processor()>",
                 "machine": "<platform.machine()>"},
    "os": "<platform.platform()>",
    "threads": {"cpu_count": 20, "OMP_NUM_THREADS": null, "OPENBLAS_NUM_THREADS": null,
                "MKL_NUM_THREADS": null, "RAYON_NUM_THREADS": null},
    "python": "3.12.0", "numpy": "...", "scipy": "...", "LoopStructural": "..."
  }
}
```

`validate_case`: the four files exist; `validate_recipe` accepts the
recipe; the three digests are equal to the files; `case_tags` equals
`tags`.

### D8. Required cases of a stage (FR-011)

A stage spec writes `tests/model_golden/stages/<stage>.yaml`:

```yaml
stage: "009"
exclude_tags: [fold, p1, p2]
cases: [an_dipping_plane, an_erosional_unconformity, ...]
```

`load_stage` reads it with `parse_recipe_text(text, json_format=False)`;
the keys are closed (`stage`, `exclude_tags`, `cases`); an unknown tag or
an unknown case id is a `ValueError`. `test_cases.py` checks, for each stage
file, that `cases == cases_without_tags(exclude_tags)`. So a new case that a
stage must build fails that test until the stage file lists it. A stage can
also omit `exclude_tags` (empty list) and list cases by hand; then the test
only checks that the ids exist.

### D9. Reason check (`reference_reason.py`, SC-006)

```python
REASON_PREFIX: str = "Golden-reference-reason:"
REFERENCE_DIR: str = "tests/model_golden/cases/"

def changed_reference_files(base: str) -> List[str]: ...  # git diff --name-only <base>...HEAD -- tests/model_golden/cases/
def has_reason(body: str) -> bool: ...                    # a line that starts with the prefix and has non-blank text after it
def main(argv: Optional[List[str]] = None) -> int: ...    # --base REF; body from env PR_BODY
```

`main` exits `1` and prints the changed files and the required line if a
reference file changed and the body has no reason; else `0`.

### D10. Test markers and CI

`pyproject.toml` `[tool.pytest.ini_options]`:

```toml
addopts = "--import-mode=importlib -m \"not golden_slow and not example_gallery\""
markers = [
    "golden_slow: large build cases of spec 008; run in the separate CI job",
    "example_gallery: runs every example script; run in the example CI job",
]
```

A later `-m` on the command line replaces the one in `addopts`
(`pytest -m golden_slow`).

`tests/examples/test_example_gallery.py`:

```python
EXAMPLES: List[Path] = sorted(Path("examples").glob("*/plot_*.py"))   # from the repository root
def run_example(path: Path, cwd: Path, timeout: float = 3600.0) -> subprocess.CompletedProcess: ...
```

`run_example` runs `[sys.executable, str(path.resolve())]` in `cwd` with
`MPLBACKEND=Agg` and `PYVISTA_OFF_SCREEN=true` added to the environment,
`capture_output=True`, `text=True`. The test is parametrised over
`EXAMPLES` (id = path relative to `examples/`), marked `example_gallery`,
uses `tmp_path` as `cwd`, and asserts return code 0 with the last 50 lines
of stderr in the message. A second test (not marked) runs `run_example` on a
temporary script `raise SystemExit(3)` and checks return code 3 (SC-005).

New workflow `.github/workflows/model-golden.yml`, on `pull_request` and
`push` to `master`, and `workflow_dispatch`; `permissions: contents: read`;
three jobs on `ubuntu-latest`:

1. `example-gallery` (FR-008): Python 3.12; apt `libosmesa6-dev
   libgl1-mesa-dev`; `pip install -e .[docs]`; replace `vtk` with
   `vtk-osmesa==9.3.0` (index URL of `documentation.yml`); env
   `PYVISTA_OFF_SCREEN=true`, `MPLBACKEND=Agg`; run
   `pytest -m example_gallery tests/examples -v`.
2. `golden-slow` (FR-010): install as `tester.yml` does (conda packages,
   `pip install .`); run `pytest -m golden_slow tests/model_golden tests/integration -v`.
3. `reference-reason` (SC-006): only `if: github.event_name ==
   'pull_request'`; `actions/checkout@v4` with `fetch-depth: 0`; env
   `PR_BODY: ${{ github.event.pull_request.body }}`; run
   `python -m tests.model_golden.reference_reason --base origin/${{ github.base_ref }}`.
   The body goes through the environment, never into the shell text.

## Components and files

| Component | Files |
|---|---|
| C1 Suite package | `tests/model_golden/__init__.py`, `cases.py`, `engines.py`, `measures.py`, `compare.py`, `analytic.py`, `regenerate.py`, `reference_reason.py`, `README.md` |
| C2 Suite tests | `tests/model_golden/test_measures.py`, `test_cases.py`, `test_engines.py`, `test_compare.py`, `test_analytic.py`, `test_regenerate.py`, `test_reference_reason.py`, `test_example_cases.py`, `test_regularisation_sensitivity.py` |
| C3 Generated references | `tests/model_golden/cases/` |
| C4 Example gallery | `tests/examples/__init__.py`, `tests/examples/test_example_gallery.py` |
| C5 CI and markers | `pyproject.toml`, `.github/workflows/model-golden.yml`, `tests/integration/test_recipe_examples.py` (marker only) |
| C6 Docs and measurements | `ROADMAP.md`, `specs/008-model-golden-suite/measurements.md` |

### Files

- `tests/model_golden/__init__.py`
- `tests/model_golden/cases.py`
- `tests/model_golden/engines.py`
- `tests/model_golden/measures.py`
- `tests/model_golden/compare.py`
- `tests/model_golden/analytic.py`
- `tests/model_golden/regenerate.py`
- `tests/model_golden/reference_reason.py`
- `tests/model_golden/README.md`
- `tests/model_golden/test_measures.py`
- `tests/model_golden/test_cases.py`
- `tests/model_golden/test_engines.py`
- `tests/model_golden/test_compare.py`
- `tests/model_golden/test_analytic.py`
- `tests/model_golden/test_regenerate.py`
- `tests/model_golden/test_reference_reason.py`
- `tests/model_golden/test_example_cases.py`
- `tests/model_golden/test_regularisation_sensitivity.py`
- `tests/model_golden/cases/`
- `tests/examples/__init__.py`
- `tests/examples/test_example_gallery.py`
- `tests/integration/test_recipe_examples.py`
- `pyproject.toml`
- `.github/workflows/model-golden.yml`
- `ROADMAP.md`
- `specs/008-model-golden-suite/measurements.md`

Files that the tasks read and do not change: `tests/integration/recipe_examples.py`,
`tests/fault_evaluation/regenerate.py`, `.github/workflows/tester.yml`,
`.github/workflows/documentation.yml`, `.github/workflows/native.yml`,
`LoopStructural/modelling/core/_recipe_io.py`, `_recipe_schema.py`.

## Tests

- **Unit** (default run): `test_measures.py` (grid order, surface distance
  of a known plane, OP5 boundary rule, tier tolerances, save and load of
  `CaseResult`), `test_cases.py` (FR-001 example coverage, tags, stage
  files), `test_engines.py` (registry, solver rewrite), `test_compare.py`
  (report schema, `not_supported`, required, failure text names the case,
  measure, feature and difference), `test_regenerate.py` (`--write` needs
  `--reason`, validation finds a changed file), `test_reference_reason.py`.
- **Analytic** (default run, SC-002): each `an_*` case built with `python`
  passes its checks and `compare_engines("reference", "python",
  tier="re-solve", cases=[id])`.
- **Examples** (`golden_slow`, SC-001): each `ex_*` case passes
  `compare_engines("reference", "python", tier="re-solve", cases=[id])`.
- **Sensitivity** (`golden_slow`, SC-004): for each `ex_*` case, multiply
  `settings.regularisation` of every feature by 10 (absent: `10.0`; a list:
  each item), build with `python`, compare with the stored reference in the
  re-solve tier: the report must not pass (OP10).
- **Gallery** (`example_gallery`, FR-008, SC-005).

## Test commands

```text
pytest tests/model_golden -q
pytest -m golden_slow tests/model_golden tests/integration -q
pytest -m example_gallery tests/examples -q
python -m tests.model_golden.regenerate
python -m tests.model_golden.compare --engine-a python-cg --engine-b python-native-solver --tier re-solve
ruff check LoopStructural packages
pytest
```

## Requirement coverage

| Requirement | Planned work |
|---|---|
| FR-001 | D2 `EXAMPLE_CASES` (one case for each function of `recipe_examples.py`), coverage test in `test_cases.py`, T014 writes the cases |
| FR-002 | D2 and D7: each case is `recipe.yaml` (spec 012 version 2) and `data.csv`; every engine builds from the same file (D3) |
| FR-003 | D4 `capture` and `compare_results` (ids on 100 x 100 x 50, surface distance, misfit, displacement, NaN points) |
| FR-004 | D4 `TIERS`; OP3, OP4, OP5 fill the gaps |
| FR-005 | D5, six analytic cases; OP1 (fold fallback), OP2 (tolerances) |
| FR-006 | D6 `compare_engines`, `Report`, report JSON, CLI |
| FR-007 | D6 `compare_case` step 4 (`not_supported` with the reason; the run continues) |
| FR-008 | D10 `test_example_gallery.py` and the `example-gallery` job |
| FR-009 | D7 `regenerate.py` (`--write --reason` only), D9 reason check |
| FR-010 | D10 markers and the `golden-slow` job; T001 measures the time before, T019 the time after (`measurements.md`) |
| FR-011 | D8 stage files, `load_stage`, `required` in records, `Report.passed` |
| FR-012 | D7 `provenance()` in `reference.json` (OP8) |
| SC-001 | `test_example_cases.py` (T015) |
| SC-002 | `test_analytic.py` (T010) |
| SC-003 | T018 runs the CLI with `python-cg` and `python-native-solver` and records the result |
| SC-004 | `test_regularisation_sensitivity.py` (T015, OP10) |
| SC-005 | `test_example_gallery.py` failure test; the `example-gallery` job on master (T017, T019) |
| SC-006 | `reference_reason.py`, `test_reference_reason.py`, the `reference-reason` job |

No gap. The tolerances that the spec does not give are OP2 to OP5.

## Risks

- **Run time of the slow job.** `capture` evaluates every feature (frames:
  three coordinates) on 500 000 points. A fault network can take minutes.
  The job has no time limit other than the GitHub default (6 h).
- **Fold accuracy.** The fold amplitude is damped (interpolation golden
  README, F3). `an_fold` can fail with 5 m (OP2). Then the task stops and
  reports.
- **Example insensitivity** (OP10).
- **Fault sign.** The analytic fault data must use the LoopStructural slip
  convention; D5 says that the truth wins.
- **Native solver.** SC-003 needs the native core. It is built only in
  T018 (`maturin develop`); CI does not run SC-003.

## Handover

Specs 009, 010 and 011 plan against this section. Their acceptance gate is
the report of `compare_engines`.

**Build cases.** A case is the folder `tests/model_golden/cases/<case id>/`
with `recipe.yaml` (spec 012 recipe version 2, data source
`{kind: reference, path: data.csv}`), `data.csv`, `reference.npz` and
`reference.json`. Ids: `ex_<function>` (example models, marker
`golden_slow`) and `an_<name>` (analytic: `an_flat_layers`,
`an_dipping_plane`, `an_fault_throw`, `an_fault_tip`,
`an_erosional_unconformity`, `an_fold`). Only
`python -m tests.model_golden.regenerate --write --reason TEXT` writes them,
and a pull request that changes them needs a body line
`Golden-reference-reason: <text>`.

**Engines.**

```python
from tests.model_golden.engines import Engine, NotSupported, register_engine, recipe_engine
Engine(name: str, build: Callable[[Path, bool], GeologicalModel])
# build(recipe_path, solved_fields) -> a built GeologicalModel
# solved_fields=True: load <stem>.fields.npz next to the recipe (same-field tier); no solve
# solved_fields=False: load the recipe and build it (re-solve tier)
# raise NotSupported(reason) (or NotImplementedError / ImportError) for a case it cannot build
```

Built-in names: `python` (recipe as written), `python-cg`,
`python-native-solver`, and `reference` (the stored results; only as
engine A, only in the re-solve tier). A stage spec adds its engine with
one `register_engine(...)` line at the end of `tests/model_golden/engines.py`.
The engine returns a `GeologicalModel`; the measures use only
`evaluate_model`, `model.features` (`evaluate_value`, `evaluate_gradient`,
`get_data`), `model.faults` (`evaluate_displacement`),
`model.stratigraphic_column` and `model.bounding_box`.

**Comparison.**

```python
from tests.model_golden.compare import compare_engines, Report
report = compare_engines("python", "native-model", tier="same-field", stage="009")
assert report.passed, report.summary()
```

CLI: `python -m tests.model_golden.compare --engine-a A --engine-b B
--tier {same-field,re-solve} [--stage NNN] [--case ID ...] [--report PATH]`;
exit code 0 = pass.

**Tiers** (`measures.TIERS`, `s` = box size):

| Measure | same-field | re-solve |
|---|---|---|
| values (20 x 20 x 20) | <= `1e-8 s` | not measured |
| gradients | <= `1e-6 |grad A|` | not measured |
| surface distance | <= `1e-8 s` | <= `1e-3 s` |
| model ids (100 x 100 x 50) | equal, except boundary cells (OP5) | >= 99.5 % of cells equal |
| value misfit (a distance) | `|b - a| <= 1e-8 s` | `b <= max(1.1 a, 1e-3 s)` |
| orientation misfit (degrees) | `|b - a| <= degrees(1e-6)` | `b <= max(1.1 a, 0.0573)` |
| fault displacement (20 x 20 x 10) | <= `1e-8 s` | <= `1e-3 s` |
| NaN points | 0 differences outside boundary cells | 0 differences outside boundary cells |

The same-field tier solves each case once with the `python` engine and
writes the solved-field file of spec 012 in a temporary folder; both
engines load it. Spec 012 writes that file only for `BaseStructuredSupport`
supports, so a P2 case is `not_supported` in the same-field tier until a
later spec extends the file (spec 011 needs this for its P2 fields).

**Report.** JSON document `LoopStructural.ModelGoldenReport`, version 1
(D6): `engine_a`, `engine_b`, `tier`, `stage`, `commit`, `created`,
`passed`, `counts`, `records`. A record has `case`, `tier`, `measure`
(`build`, `model_id_agreement`, `surface_distance`, `value_misfit`,
`orientation_misfit`, `fault_displacement`, `nan_points`, `value`,
`gradient`, `analytic`), `feature`, `value_a`, `value_b`, `difference`,
`tolerance`, `status` (`pass`, `fail`, `not_supported`, `error`), `reason`,
`required`. `passed` is false if a record is `fail` or `error`, or if a
`not_supported` record has `required: true`.

**Required cases (FR-011).** A stage writes
`tests/model_golden/stages/<stage>.yaml` with `stage`, `exclude_tags` and
`cases` (D8). Tags: `fold`, `p1`, `p2`, `fault`, `splay`, `unconformity`,
`region`, `inequality` (`cases.case_tags`). For example, 009 FR-013 is
`exclude_tags: [fold, p1, p2]`; 010 FR-011 is
`[fold, p1, p2, region, inequality]`; 011 FR-010 is `[region, inequality]`.
`cases_without_tags(exclude)` gives the list; a test keeps the list and the
tags equal.

**Regeneration.** `python -m tests.model_golden.regenerate` validates;
`--write --reason TEXT [--case ID]` writes. Each `reference.json` records
the commit, the CPU, the operating system, the thread settings and the
reason (D7).
