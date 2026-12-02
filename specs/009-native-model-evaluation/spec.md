# Feature spec: Native model core, stage 1: evaluate a built model

**Feature**: `009-native-model-evaluation` | **Created**: 2026-12-02 | **Status**: Draft

**Input**: The maintainer wants a model engine in Rust behind the Python
`GeologicalModel` API (ROADMAP Stage 5). The Python class stays the entry
point. The logic moves to a native model that holds the state of the model.
This first stage makes the native model evaluate a model that is already
built. Specs 010 and 011 move the build.

<!--
A spec says WHAT the user needs and WHY. It does not say HOW.
Write in ASD-STE100 Simplified Technical English.
-->

## Context

- Spec 007 (pull request 431) adds the package `loop-model-core`. It
  restores points through faults and evaluates fields and gradients of
  faulted features natively. Python keeps the model. Before each call it
  makes a snapshot of the faults for the native code and checks that the
  snapshot is still valid.
- Measurements of 2026-11-27 (branch of pull request 431, i7-12700H):
  - With the native path, `evaluate_model` of the 94-fault model at 5000
    points takes 0.06 s, and the evaluation of 500 000 points of a
    stratigraphy or faulted model takes 0.03 to 0.29 s.
  - In the build of the 94-fault model (179 s), 105 s is in 78 420 calls
    that restore an average of 3 points. The validity check of the snapshot
    costs about 30 ms per call (Python). The native restoration of 3 points
    costs 0.03 ms.
- The cost is at the border between Python and native code, not in the
  computation. A native model that owns the state has no snapshot to check.
- Stage 3 of the ROADMAP gives a recipe (YAML or JSON) that describes a
  model and its data. It is the contract between the Python API and the
  native model.
- The QGIS plugin imports internal modules of LoopStructural
  (`modelling.features`, `.fold`, `.builders`, `._feature_converters`,
  `modelling.core.fault_topology`, `modelling.core.stratigraphic_column`).
  The maintainer owns the plugin. On 2026-12-02 the maintainer decided
  that the plugin changes together with LoopStructural, so these internal
  modules are no longer frozen (C-001).
- The maintainer decided on 2026-12-02: PyPI is the only distribution;
  conda is not used. Prebuilt wheels are built in CI.
- Dependencies: spec 007 merged; spec 008 (golden suite) merged.
- Words used in this spec:
  - **native model**: one object in native code that holds the bounding
    box, the features, the faults, the stratigraphic column and the solved
    fields of a model.
  - **facade**: the Python `GeologicalModel` and its feature objects, which
    call the native model.
  - **feature proxy**: a Python object that names one feature of the native
    model and forwards calls to it.
  - **supported model**: a model whose features, faults and fields the
    native model can hold (FR-004).

## User scenarios and tests

### User story 1: Evaluate a built model natively (priority: P1)

A user builds a model with the present Python code. LoopStructural gives
the built model to the native model once. After that, `evaluate_model`,
`evaluate_model_gradient`, `evaluate_feature_value` and
`evaluate_feature_gradient` run in the native model, with no per-call
check of the state.

**Why this priority**: it removes the cost at the border and makes the
native model the owner of the evaluation state. Specs 010 and 011 build on
this owner.

**Independent test**: build each case of spec 008, evaluate with the native
model and with the present code, and compare.

**Acceptance scenarios**:

1. **Given** a supported model, **when** it is evaluated at a grid of
   points, **then** the results agree with the present code within the
   tolerances of spec 007 (1e-8 × box size), with the same NaN points and
   model ids.
2. **Given** a supported model, **when** 10 000 calls of 3 points each are
   made, **then** the total time is less than 1 s.

### User story 2: The Python API does not change (priority: P1)

A user script uses `GeologicalModel` and the public methods of its features
as before. Feature objects that a user gets from the model are feature
proxies, and they answer the same public calls. The QGIS plugin is changed
in the same release where an internal module that it uses changes.

**Why this priority**: the `GeologicalModel` API is a hard compatibility
boundary (constitution).

**Independent test**: run the full test suite and the QGIS-plugin
compatibility job with the native model on.

**Acceptance scenarios**:

1. **Given** a script that calls `model["strati"].evaluate_value(points)`,
   **when** it runs, **then** it gets the same result as before.
2. **Given** the plugin version that is released with this change, **when**
   its import and test suite runs against this change, **then** it passes.

### User story 3: Edit, then evaluate again (priority: P1)

A user changes a model after it is built (for example the data of a
feature, a fault displacement, or a regularisation weight) and calls
`model.update()`. The native model gets the new state, and the next
evaluation uses it.

**Why this priority**: users edit models interactively (QGIS plugin,
`examples/3_fault/plot_4_updating_fault_geometry.py`). A stale native model
gives wrong results without an error.

**Independent test**: change one parameter of each kind, update, and
compare with a model built from the start with the new parameter.

**Acceptance scenarios**:

1. **Given** a built model, **when** the user changes a fault displacement
   and calls `update`, **then** the next evaluation is the same as for a
   model built with the new displacement.
2. **Given** a change to one feature, **when** the model updates, **then**
   only that feature and the features that depend on it are given to the
   native model again.

### User story 4: Parts that the native model does not hold (priority: P2)

A user has a model with a part that the native model cannot hold (for
example a feature defined by a Python function). The model still works.

**Why this priority**: users must never be blocked.

**Acceptance scenarios**:

1. **Given** a model with a feature defined by a Python function, **when**
   it is evaluated, **then** that feature is evaluated in Python and the
   others natively, and the result is correct.
   [NEEDS CLARIFICATION: see C-002.]

### Edge cases

- A model with no faults, with one fault, and with the 94-fault model.
- Points outside the bounding box, and NaN points.
- A feature that is not built yet: an error that names the feature, as
  today.
- Two Python threads evaluate the same model at the same time: correct
  results. A thread that changes the model while another evaluates: a clear
  error, not a wrong result.
- A pickled model or a recipe saved with an older version: it loads.

## Requirements

### Functional requirements

- **FR-001** (story 1): The native model MUST hold the bounding box, the
  stratigraphic column, the features, the faults and their relations
  (which faults act on a feature, which faults cut a fault) and the solved
  fields of a supported model.
- **FR-002** (story 1): The native model MUST evaluate model ids, model
  gradients, feature values and feature gradients with the semantics of
  the present code (restore order, block sides, unconformities, regions,
  NaN rules).
- **FR-003** (story 1): After the state is given once, an evaluation call
  MUST NOT check or rebuild the state of the whole model in Python.
- **FR-004** (story 1): A supported model has only: structured-grid fields,
  faults with built-in displacement profiles, unconformities, and the
  regions that the present native fault kernel supports.
- **FR-005** (story 2): `GeologicalModel` and the feature objects it returns
  MUST keep their public methods. Internal modules MAY change; each change
  MUST have a `COMPAT.md` entry, and the plugin MUST be changed in the same
  release (C-001).
- **FR-006** (story 3): A change to the model through the Python API MUST
  mark the changed feature and the features that depend on it as stale.
  The next `update` or evaluation MUST give only the stale parts to the
  native model.
- **FR-007** (story 4): A model with parts that are not supported MUST give
  correct results. [NEEDS CLARIFICATION: see C-002.]
- **FR-008**: A setting and an environment variable MUST turn the native
  model off, as for spec 007.
- **FR-009**: Evaluation MUST be safe from several Python threads. A change
  during an evaluation MUST raise an error.
- **FR-010**: The native model MUST be in a package with prebuilt wheels for
  Linux (x86_64, aarch64), macOS (x86_64, arm64) and Windows (x86_64),
  published on PyPI.

## Success criteria

- **SC-001**: All build cases of spec 008 that are supported pass the
  comparison with the present code at the tolerances of spec 007.
- **SC-002**: 10 000 calls of 3 points each on the 94-fault model take less
  than 1 s in total (today about 300 s through the snapshot check).
- **SC-003**: `evaluate_model` at 5000 points on the 94-fault model is not
  slower than with spec 007 (0.06 s).
- **SC-004**: The full test suite passes with the native model on and off,
  and the QGIS-plugin compatibility job passes against the plugin version
  released with this change.
- **SC-005**: The edit scenarios of story 3 give the same results as a model
  built from the start.

## Out of scope

- The build (assembly and solve) of features: spec 010.
- Folds and tetrahedral meshes: spec 011.
- Intrusions: they stay in Python until Stage 6.
- The removal of the Python evaluation path. It stays as the reference until
  spec 011 is done. [NEEDS CLARIFICATION: see C-003.]

## Clarifications

- **C-004 Entry point.** Does `GeologicalModel` stay in Python? **Answer**
  (maintainer, 2026-12-02): yes. It is the Python API and entry point. The
  logic and the implementation move to a native model.
- **C-005 Distribution.** **Answer** (maintainer, 2026-12-02): PyPI only.
  Conda may be removed. Wheels are built in CI.
- **C-001 Internal API.** Which internal objects must keep working for the
  plugin and for users? **Answer** (maintainer, 2026-12-02): the
  maintainer owns the QGIS plugin, and it can change. The public
  `GeologicalModel` API stays. Internal modules can change; the plugin is
  changed in the same release. Default (the maintainer can change it): no
  deprecation shim for an internal module, only a `COMPAT.md` entry.
- **C-002 Python functions in a model.** Features and profiles defined by a
  Python function (`LambdaGeologicalFeature`, `AnalyticalGeologicalFeature`,
  Python fault profiles, region functions): [NEEDS CLARIFICATION: (a) the
  native model calls back into Python for them (slow, but nothing breaks);
  (b) they stay outside the native model, and the facade combines the
  results; (c) they are removed at 2.0 and replaced by built-in types.
  Recommended: (b) now, decide (c) before 2.0.]
- **C-003 The Python path.** [NEEDS CLARIFICATION: is the Python evaluation
  path removed at the end of each stage, or only after spec 011?
  Recommended: keep it until the spec 008 comparison passes for the stage,
  then remove it in the next stage, so two engines never live longer than
  one stage.]
- **C-006 Version.** [NEEDS CLARIFICATION: does this ship in 1.x with the
  native model on by default, or only in 2.0? Recommended: 1.x, on by
  default when installed, because the API does not change.]
