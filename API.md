# API contract

Companion to `ROADMAP.md` (staged plan) and `COMPAT.md` (deprecation-shim
changelog). This file defines *which* symbols are covered by the
versioning policy in `ROADMAP.md` ("1.x stays truly backward compatible"),
so that both contributors and the eventual Stage 5 graph-backend rewrite
know exactly what they must not break silently.

## Tiers

- **Stable** — covered by the `COMPAT.md` policy: any signature change,
  rename, or move requires a deprecation shim kept for >= 2 minor
  releases, logged in `COMPAT.md`. Checked in CI by
  `tests/unit/test_public_api_contract.py` against
  `tests/fixtures/api_surface_snapshot.json`.
- **Provisional** — works, used internally and/or by early adopters, but
  has not yet gone through a release cycle. No compatibility guarantee
  until promoted to stable.
- **Internal** — anything `_`-prefixed (methods, modules). No guarantee,
  can change or move at any time. The QGIS plugin currently imports one
  internal module directly (`modelling.features._feature_converters`) —
  see "Known internal-path consumers" below; this is being fixed by
  promoting that functionality to a provisional public method rather than
  changing the private module.

### Tier transition policy

- **Provisional -> Stable** requires all of the following:
  1. At least one public release containing the provisional symbol.
  2. No signature churn during that release cycle.
  3. Signature captured by the API snapshot test.
  4. At least one user-facing example or docs reference.
- **Stable -> Removed** requires deprecation handling per `COMPAT.md` and
  must never happen in 1.x without a compatibility shim period.

### What counts as a breaking API change

For **Stable** symbols, all of the following are treated as breaking unless
handled through documented deprecation + shims:
- Renaming, moving, or removing a symbol.
- Changing positional parameter order or required/optional status.
- Renaming parameters used by keyword arguments.
- Changing default argument values in a way that changes behavior.
- Changing return type/shape or units/coordinate conventions.
- Changing exception behavior that callers are expected to handle.

Marked with `@public_api(tier=...)` from `LoopStructural/utils/_api_registry.py`
— a no-op decorator at call time, it just records `(qualified_name,
signature, tier)` for the CI signature-snapshot check. It is deliberately
not a `Protocol`/ABC: forcing the future graph-backend engine (`ROADMAP.md`
Stage 5) to implement a fixed interface class is premature before that
stage's design work happens. A registry + signature-diff test catches
accidental breaks without pre-committing to a rigid shape now.

For symbols LoopStructural re-exports but doesn't define (`Surface`,
`ValuePoints`, `VectorPoints`, `Observable` — all owned by `loop_common`, a
separately-releasable package per `ROADMAP.md` Stage 2), `@public_api` can't
be applied at the definition site without giving `loop_common` a
LoopStructural-specific dependency. Instead `register_external_stable(qualname,
obj)` is called once from the LoopStructural module that re-exports the
symbol (`LoopStructural/geometry/__init__.py`, `LoopStructural/utils/observer.py`)
to record the same registry entry. `BoundingBox` is registered the same way
but is *not* re-exported from `loop_common`: the two implementations diverged
onto incompatible constructor/property surfaces (`global_origin`/
`global_maximum` reprojection vs. `local_origin`/`local_rotation` affine
transform — see `ROADMAP.md` 2c-3), so `LoopStructural.geometry.BoundingBox`
stays the local `LoopStructural/geometry/_bounding_box.py` implementation
until that's reconciled.

Contract-test scope note: the snapshot test protects symbol presence and
signatures, not full behavioral equivalence. Behavioral stability must be
covered by unit/integration/example tests for the relevant stable surface.

## How the stable surface is actually enforced

Three mechanisms, layered by what they can and can't catch, all run in CI on
every push/PR to `master` (`tester.yml`) and, redundantly for the
plugin-facing subset, in `qgis-compat.yml`:

1. **Signature drift** — `tests/unit/test_public_api_contract.py` diffs
   `get_stable_surface()` (every `@public_api(tier="stable")`-registered
   callable, plus `register_external_stable` entries) against the checked-in
   `tests/fixtures/api_surface_snapshot.json`. A changed, added, or removed
   entry fails the test unless it's also logged in `COMPAT.md` (for
   changes/removals) — new stable entries must be added to the snapshot
   deliberately, as a statement "yes, this signature is now the accepted
   baseline."
2. **Symbol/module-path existence** — `tests/unit/test_stable_api_surface.py`
   asserts every module path in the "QGIS-plugin compatibility" list below
   still imports, every top-level symbol (`GeologicalModel`, `FaultTopology`,
   `StratigraphicColumn`, `getLogger`) still resolves, and the classes with
   no useful call-signature to snapshot (`FeatureType`,
   `FaultRelationshipType`, `StratigraphicColumnElementType` — Enums) still
   contain every currently-protected member name. This catches renames/moves
   the signature snapshot can't (an Enum member isn't a callable), and runs
   locally with plain `pytest`, no plugin checkout needed.
3. **Real-world consumer regression** — `.github/workflows/qgis-compat.yml`
   installs this branch's LoopStructural over the QGIS plugin's pinned
   version and runs the plugin's own non-QGIS test suite against it, which
   catches everything the first two are structurally blind to (behavior
   changes within an unchanged signature).

None of these three replace behavioral tests for the stable surface itself —
they guarantee the surface exists with the promised shape, not that it does
the same thing it used to.

## Stable surface (as of this policy, 2026-07-24)

`LoopStructural.GeologicalModel`:
- Construction: `__init__`, `from_processor`, `from_file`
- Feature creation: `create_and_add_foliation`, `create_and_add_fold_frame`,
  `create_and_add_folded_foliation`, `create_and_add_folded_fold_frame`,
  `create_and_add_intrusion`, `create_and_add_domain_fault`,
  `create_and_add_fault`
- Unconformities: `add_unconformity`, `add_onlap_unconformity`
- Feature access: `__getitem__`, `__contains__`, `get_feature_by_name`,
  `feature_names`, `fault_names`, `faults` (property)
- Evaluation: `evaluate_model`, `evaluate_model_gradient`,
  `evaluate_feature_value`, `evaluate_feature_gradient`,
  `evaluate_fault_displacements`
- Solve: `update`
- Geometry: `scale` (deprecated, use `bounding_box.project`), `rescale`
  (deprecated, use `bounding_box.reproject`), `regular_grid`,
  `bounding_box` (property)
- Stratigraphy: `stratigraphic_column` (property), `stratigraphic_ids`
- Output: `get_fault_surfaces`, `get_stratigraphic_surfaces`,
  `get_block_model`, `save`, `to_file`, `to_dict`
- Data: `data` (property)

Other classes already depended on directly by the QGIS plugin, therefore
stable regardless of whether `GeologicalModel` alone would need them
exposed:
- `LoopStructural.StratigraphicColumn`, `LoopStructural.FaultTopology`
- `LoopStructural.modelling.core.fault_topology.FaultRelationshipType`
- `LoopStructural.modelling.core.stratigraphic_column.StratigraphicColumnElementType`
- `LoopStructural.modelling.features.FeatureType`
- `LoopStructural.modelling.features.StructuralFrame`
- `LoopStructural.modelling.features.fold.FoldFrame`
- `LoopStructural.modelling.features.builders.StructuralFrameBuilder`,
  `FaultBuilder`, `GeologicalFeatureBuilder`, `FoldedFeatureBuilder`
- `LoopStructural.geometry.BoundingBox` (+ `Surface`, `ValuePoints`,
  `VectorPoints`)
- `LoopStructural.getLogger`
- `LoopStructural.utils.observer.Observable`

## Provisional surface

- `GeologicalModel.create_and_add_feature(feature_type, name, **params)` —
  new generic dispatch entry point (see below). Existing
  `create_and_add_*` methods are stable wrappers around this; the generic
  method itself is provisional until it's shipped in a release and proven
  stable.
- `GeologicalModel.add_fold_to_feature`,
  `GeologicalModel.convert_feature_to_structural_frame` — promoted from
  the internal `_feature_converters` module (logic unchanged).
- Model recipe serialization (`ROADMAP.md` Stage 3a–3c and spec 012), all in
  `LoopStructural.modelling.core.geological_model`:
  - Recipe version 2 is the current format. It is YAML 1.2, read and written
    with `ruamel.yaml`. The schema file is
    `LoopStructural/modelling/core/recipe_v2.schema.json`.
  - Each kind has closed settings. A setting that the schema does not name is
    an error.
  - Relations are explicit. The build order comes from the relations, not
    from the order of the entries in the file.
  - `GeologicalModel.save_recipe(filename, data_reference=None, *, solved_fields=False)` —
    writes the recipe. `data_reference` names an external CSV file instead of
    embedding the data. If `solved_fields=True`, the solved fields are written
    to `<stem>.fields.npz` next to the recipe.
  - `GeologicalModel.load_recipe(filename, *, solved_fields=True)` — reads the
    recipe. If `solved_fields=True` and `<stem>.fields.npz` exists, the model
    loads the solved fields and needs no new solve.
  - Version 1 JSON recipes still load.
  - `GeologicalModel.to_recipe_json` and JSON output from `save_recipe` (a
    `.json` file name) are deprecated. They are removed at 2.0.
  - `GeologicalModel.to_recipe_dict(data_reference=None)` /
    `GeologicalModel.from_recipe_dict(recipe)` work on the version 2 dictionary.
  - See `tests/unit/modelling/test_geological_model.py` for roundtrip
    examples covering inline data, file references, and feature/fault
    relationships.
- Structured logging/timing (`ROADMAP.md` Stage 1b), all in
  `LoopStructural/utils/_log_sinks.py` and `_log_timing.py`, re-exported
  from `LoopStructural.utils` and top-level `LoopStructural`:
  - `LogSink` — ABC extension point for routing LoopStructural log records
    into a host application's own system (subclass and implement `emit`).
    A plain `Callable[[logging.LogRecord], None]` works too, without
    subclassing.
  - `StreamSink`, `FileSink`, `SqliteSink` — built-in `LogSink`
    implementations. `SqliteSink` stores structured fields (`stage`,
    `event`, `duration_s`, `run_id`) in dedicated columns and exposes
    `.query(...)` for querying run history.
  - `add_sink(sink)` / `remove_sink(handler)` — attach/detach a sink (or
    plain callable) to every current *and future* LoopStructural logger.
    This is the pattern the QGIS plugin's current "hook into the
    LoopStructural logger" approach should migrate to, though the old
    approach (calling `logging.getLogger(name).addHandler(...)` directly
    on a logger returned by `getLogger`) still works unchanged.
  - `timed_stage(logger, stage, **extra)` (context manager) /
    `timed(stage=None)` (decorator) — instrumentation helpers that log a
    `start`/`end` pair with a `duration_s` field around a block or
    function call. `GeologicalModel.update` is instrumented with
    `timed_stage(logger, "update", ...)` as the first real usage.
  - `getLogger` itself is promoted to enforced-**stable** (see below) as
    part of this work — its signature/behavior are unchanged, only
    tracked by the registry now.
- Fault blocks: evaluation of a feature as it is in one fault block. A block
  maps fault names to `+1` (hanging wall), `-1` (footwall) or `0` (absent);
  each fault it names restores every point as if the point were on that side,
  so the result has no jump across those faults. The block is an argument
  only: no state changes, so calls with different blocks can run in parallel.
  On the other side of its fault a block takes the smooth continuation of the
  displacement profile of its side (C2 at the fault; exact up to 0.25 in gx,
  constant beyond 0.5), not the mirror image; the module setting
  `LoopStructural.utils._fault_block.BLOCK_EXTENSION = "mirror"` gives the
  mirror image for comparisons. See
  `tests/unit/modelling/test_fault_block_extension.py`.
  - `GeologicalModel.evaluate_feature_block_value(feature_name, xyz, block, *, ignore_regions=True)` /
    `GeologicalModel.evaluate_feature_block_gradient(...)`.
  - `FaultSegment.evaluate_frame_value(points, coordinate=0, *, block=None)` /
    `FaultSegment.evaluate_frame_gradient(...)` — one fault frame coordinate
    without the fault regions, optionally in a block of the younger faults.
  - `FaultSegment.evaluate_tip_value(points, *, block=None)` /
    `FaultSegment.evaluate_tip_gradient(...)` — `min(1 - |g|)` over the
    frame coordinates whose displacement profile is zero at `|g| = 1`.
  - The keyword `block` on `GeologicalFeature.evaluate_value` /
    `evaluate_gradient` and on `FaultSegment.apply_to_points` /
    `evaluate_value` / `evaluate_displacement` (both unregistered; the
    keyword is new and optional, so existing calls are unchanged).
  - See `tests/unit/modelling/test_fault_block_fields.py`.
- `GeologicalModel.get_feature_relations()` — the relations of a model as a
  plain dict (event order, displaced-by, abutment with side, truncation by
  unconformities); reads the builders, same before and after `update()`.
- `FaultDisplacement.tip_ends` (property) and the `tip_ends` attribute of
  the profiles — which frame coordinates carry a tip (unregistered).
- The keyword `restored_through` on `FaultSegment.apply_to_points` /
  `apply_to_vectors` and `GeologicalFeature.evaluate_value` /
  `evaluate_gradient` — faults the points have already been restored
  through (a displaced fault is applied once; unregistered).
- `GeologicalModel.add_unconformity` truncates the faults that are older
  than the unconformity (signature unchanged; the rule for "older" is in its
  doc string and the changed results are in `COMPAT.md`). The keyword
  `restored_through` is also on `UnconformityFeature.evaluate` / `__call__`.
- `GeologicalModel.position_tolerance` (attribute, default None), the keyword
  `position_tolerance` of the `create_and_add_*` methods and of
  `DiscreteInterpolator.solve_system` — a cg stop on an estimate of the
  position error of the isosurfaces, in model length units (an estimate, not
  a guarantee; unregistered).

## Known internal-path consumers

The QGIS plugin imports
`LoopStructural.modelling.features._feature_converters.add_fold_to_feature`
directly. This is not being broken — `_feature_converters` stays as-is —
but the plugin should migrate to `GeologicalModel.add_fold_to_feature`
when convenient, since that's now the supported, tested path.

Migration target: remove plugin dependence on `_feature_converters` private
imports before the Stage 5 (`2.0`) release candidate window opens.

## Extension mechanism: `FeatureBuilderRegistry`

`LoopStructural/modelling/core/_feature_registry.py` defines
`FeatureBuilderRegistry.register(feature_type: str, builder_factory)`.
Each of the 7 existing feature types is registered against a factory
function extracted unchanged from the corresponding `create_and_add_*`
method body. `GeologicalModel.create_and_add_feature(feature_type, name,
**params)` looks up the factory and calls it — this is the actual
"future-proof, allows for additions" mechanism: a new feature type (e.g.
the eventual intrusion-workflow rewrite, `ROADMAP.md` Stage 6) registers a
factory instead of requiring changes to `GeologicalModel`'s source.
