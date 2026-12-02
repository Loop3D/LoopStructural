# Feature spec: Native model core, stage 1: evaluate a built model

**Feature**: `009-native-model-evaluation` | **Created**: 2026-12-02 | **Status**: Draft, reviewed 2026-12-02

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
  faulted features natively. Python keeps the model. Before each call
  Python makes the description of the faults again and compares it with
  the description of the last call, to find out if the native fault chain
  is still valid.
- Measurements of 2026-11-27 (branch of pull request 431, i7-12700H, one
  run each):
  - With the native path, `evaluate_model` of the 94-fault model at 5000
    points takes 0.06 s.
  - This validity check costs about 30 ms for each call on the oldest
    feature of the 94-fault model (94 faults), and less on features with
    fewer faults. The native restoration of 3 points costs 0.03 ms.
  - During the build of the 94-fault model (179 s with the scipy `cg`
    solver), 78 420 calls restore 3 points on average and take 105 s in
    total (about 1.3 ms for each call). This cost is in the build, which
    stays in Python in this stage; spec 010 removes it.
- The cost is at the border between Python and native code, not in the
  computation.
- In this stage the build stays in Python. Python owns the builders and the
  data. The native model gets a copy of the built state. The copy must not
  go out of date without an error (C-007).
- The QGIS plugin imports internal modules of LoopStructural. The maintainer
  owns the plugin. On 2026-12-02 the maintainer decided that the plugin
  changes together with LoopStructural, so these internal modules are no
  longer frozen (C-001, ROADMAP "QGIS-plugin compatibility").
- The maintainer decided on 2026-12-02: PyPI is the only distribution.
  Prebuilt wheels are built in CI.
- Dependencies: spec 007 merged; spec 008 (golden suite) merged.
- Words used in this spec:
  - **native model**: one object in native code that holds the bounding
    box, the features, the faults, the stratigraphic column and the solved
    fields of a model.
  - **supported feature**: a feature that the native model can hold
    (FR-004).

## User scenarios and tests

### User story 1: Evaluate a built model natively (priority: P1)

A user builds a model with the present Python code. LoopStructural gives
the built state to the native model. After that, `evaluate_model`,
`evaluate_model_gradient`, `evaluate_feature_value` and
`evaluate_feature_gradient` run in the native model for supported features,
with no check of the whole model state for each call.

**Why this priority**: it removes the cost at the border for evaluation and
makes the native model the owner of the evaluation state. Specs 010 and 011
build on this owner.

**Independent test**: build each case of spec 008 that FR-011 lists,
evaluate with the native model and with the present code, and compare with
the same-field tier of spec 008.

**Acceptance scenarios**:

1. **Given** a model with only supported features, **when** it is evaluated
   at a grid of points, **then** the results pass the same-field tier of
   spec 008.
2. **Given** the oldest feature of the 94-fault model, **when** 10 000
   evaluation calls of 3 points each are made, **then** the total time is
   less than 1 s.

### User story 2: The public API does not change (priority: P1)

A user script uses `GeologicalModel` and the public methods of its features
as before, with the same results. The QGIS plugin is changed in the same
release where an internal module that it uses changes.

**Why this priority**: the `GeologicalModel` API is a hard compatibility
boundary (constitution).

**Independent test**: run the full test suite with the native model on and
off, and the QGIS-plugin compatibility job against the plugin version that
is released with this change.

**Acceptance scenarios**:

1. **Given** a script that calls `model["strati"].evaluate_value(points)`,
   **when** it runs, **then** it gets the same result as before (same-field
   tier).
2. **Given** a script that uses `isinstance` on a feature, or reads
   `feature.builder`, `feature.interpolator` or `feature.faults`, **when**
   it runs, **then** it works as before.

### User story 3: Change, then evaluate again (priority: P1)

A user changes a model after it is built (for example the data of a
feature, a fault displacement, or a regularisation weight) and calls
`model.update()`. The next evaluation uses the new state.

**Why this priority**: users change models interactively (QGIS plugin, the
example that updates a fault geometry). A native copy that is out of date
gives wrong results without an error.

**Independent test**: change one parameter of each kind, update, and
compare with a model built from the start with the new parameter.

**Acceptance scenarios**:

1. **Given** a built model, **when** the user changes a fault displacement
   and calls `update`, **then** the next evaluation passes the same-field
   tier against a model built with the new displacement.
2. **Given** a change that the native model cannot see (C-007), **when**
   the model is evaluated, **then** the result is correct or an error
   names the change. It is never a wrong result without an error.

### User story 4: Features that the native model does not hold (priority: P2)

A user has a model with a feature that the native model cannot hold (for
example a fold, or a feature defined by a Python function). The model
still works.

**Why this priority**: users must never be blocked.

**Independent test**: evaluate the fold cases of spec 008 and a model with
a `LambdaGeologicalFeature`, with the native model on and off, and compare
with the same-field tier.

**Acceptance scenarios**:

1. **Given** a model with a feature that is not supported, **when** it is
   evaluated, **then** that feature, and each feature that depends on it,
   is evaluated in Python, the other features natively, and the result
   passes the same-field tier.

### Edge cases

- A model with no faults, with one fault, and with the 94-fault model.
- Points outside the bounding box, and NaN points.
- A feature that is not built yet: an error that names the feature, as
  today.
- Two Python threads evaluate the same model at the same time: correct
  results.
- One thread changes the model while another thread evaluates it: the
  evaluation finishes with the old state, and the change waits or raises a
  named error (FR-009).
- A pickled model, or a model saved with an older version: it loads, and
  the native state is made again on the first evaluation (FR-011).

## Requirements

### Functional requirements

- **FR-001** (story 1): The native model MUST hold the bounding box, the
  stratigraphic column, the supported features, their faults and the
  relations between them (which faults act on a feature, which faults cut
  a fault), and the solved fields.
- **FR-002** (story 1): The native model MUST evaluate model ids, model
  gradients, feature values and feature gradients with the semantics of
  the present code (restore order, block sides, unconformities, regions,
  NaN rules).
- **FR-003** (story 1): An evaluation call MUST NOT make the description of
  the whole model or its faults again to find out if the native state is
  valid.
- **FR-004** (stories 1 and 4): Support MUST be decided for each feature. A
  feature is supported if its field is on a structured grid, its faults
  use built-in displacement profiles, and its regions are of the kinds
  that the native fault kernel of spec 007 supports (unconformity regions,
  and the positive and negative regions of a fault). A feature that
  depends on a feature, region or profile that is not supported is also
  not supported.
- **FR-005** (story 2): `GeologicalModel` and the feature objects that it
  returns MUST keep their types, public methods and public attributes.
  Internal modules MAY change; each change MUST have a `COMPAT.md` entry,
  and the plugin MUST be changed in the same release (C-001).
- **FR-006** (story 3): After `update`, and before the next evaluation, the
  native state MUST equal the Python state of each supported feature.
  [NEEDS CLARIFICATION: C-007, how the native model learns about changes.]
- **FR-007** (story 4): A feature that is not supported MUST be evaluated
  in Python, and the results MUST pass the same-field tier.
- **FR-008**: A setting and an environment variable MUST turn the native
  model off, as for spec 007.
- **FR-009**: Evaluation MUST be safe from several Python threads. A change
  of the model during an evaluation MUST NOT change the result of that
  evaluation.
- **FR-010**: The native model MUST be in a package with prebuilt wheels for
  the platforms of spec 007 FR-014 (Linux x86_64 and aarch64, macOS x86_64
  and arm64, Windows x86_64), published on PyPI.
- **FR-011**: A model that is loaded (pickle or saved model) MUST make its
  native state again from the loaded Python state.
- **FR-012** (story 3): A change MUST make these parts stale (out of date),
  and specs 010 and 011 use the same rules:
  - a change of a feature definition: that feature;
  - a change of a fault: the fault, each feature that the fault acts on,
    and each fault that it cuts, with the same rule again for each of
    them;
  - a change of a fold frame or of a fold profile: each feature that the
    frame folds;
  - a change of an unconformity: the model ids and masks of the features
    below it (no field is solved again);
  - a change of the bounding box: all features.
- **FR-013** (story 1): The build cases that the native model must evaluate
  (spec 008 FR-011): all spec 008 cases without folds, P1 or P2 fields,
  Python-function features or intrusions.

## Success criteria

- **SC-001**: All cases of FR-013 pass the same-field tier of spec 008 with
  the native model on.
- **SC-002**: On the reference computer (i7-12700H, all threads), 10 000
  evaluation calls of 3 points each on the oldest feature of the 94-fault
  model take less than 1 s in total (today about 300 s: 30 ms for each
  call).
- **SC-003**: `evaluate_model` at 5000 points on the 94-fault model takes at
  most 0.07 s (median of 5 runs, reference computer; 0.06 s with spec 007).
- **SC-004**: The full test suite passes with the native model on and off,
  and the QGIS-plugin compatibility job passes against the plugin version
  released with this change.
- **SC-005**: The change scenarios of story 3 pass the same-field tier
  against a model built from the start.
- **SC-006**: A test with two threads (one evaluates, one changes the model,
  started together with a barrier) gives the old-state result and no
  wrong result, in 100 of 100 runs.

## Out of scope

- The build (assembly and solve) of features, and the cost of the
  restoration during the build: spec 010.
- Folds and tetrahedral meshes: spec 011.
- Intrusions: they stay in Python until Stage 6.
- The removal of the Python evaluation path: C-003.

## Clarifications

- **C-001 Internal API.** Which internal objects must keep working for the
  plugin and for users? **Answer** (maintainer, 2026-12-02): the
  maintainer owns the QGIS plugin, and it can change. The public
  `GeologicalModel` API stays. Internal modules can change; the plugin is
  changed in the same release. Default (the maintainer can change it): no
  deprecation shim for an internal module, only a `COMPAT.md` entry.
- **C-002 Python functions in a model.** Features and profiles defined by a
  Python function (`LambdaGeologicalFeature`, `AnalyticalGeologicalFeature`,
  Python fault profiles, region functions). [NEEDS CLARIFICATION: (a) the
  native model calls back into Python for them (slow, but nothing breaks);
  (b) they stay outside the native model, and they and their dependents
  are evaluated in Python (FR-004, FR-007); (c) they are removed at 2.0 and
  replaced by built-in types.]
- **C-003 The Python path.** [NEEDS CLARIFICATION: (a) remove the Python
  evaluation path of a stage in the next stage, after the spec 008
  comparison passes, so that two engines never live longer than one
  stage; (b) keep all Python paths until spec 011 is done; (c) keep the
  Python path as a permanent fallback.]
- **C-004 Entry point.** Does `GeologicalModel` stay in Python? **Answer**
  (maintainer, 2026-12-02): yes. It is the Python API and entry point. The
  logic and the implementation move to a native model.
- **C-005 Distribution.** **Answer** (maintainer, 2026-12-02): PyPI only.
  Conda is not used. Wheels are built in CI.
- **C-006 Version.** The ROADMAP keeps Stage 5 for 2.0, and its versioning
  policy keeps shims in 1.x. [NEEDS CLARIFICATION: (a) this spec ships in
  1.x, on by default when installed, because the public API does not
  change; (b) it ships only in 2.0.]
- **C-007 Changes to the model.** In this stage Python owns the builders,
  so a user can change the model in ways that the native model does not
  see (for example `fault.displacement *= 1.5`). [NEEDS CLARIFICATION:
  (a) the native state is made again at the end of each `update` for the
  features that the build flags mark as changed, and the spec lists the
  changes that are tracked; (b) each feature keeps a cheap revision number
  that each change increases, and the evaluation compares only that
  number; (c) story 3 moves to spec 010, and this stage gives the state
  to the native model only once, after a full build.]
