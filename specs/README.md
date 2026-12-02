# Specification index

Updated: 2026-12-02. This index records document and workflow state. It does
not certify that an implementation or a numerical acceptance gate passed.

| Spec | State | Next step or existing open point |
|---|---|---|
| [001-low-memory-interpolator](001-low-memory-interpolator/spec.md) | Spec declares ready for plan, reviewed 2026-10-27 | Follow its existing plan and task workflow. This cascade did not reassess it. |
| [002-rbf-interpolator](002-rbf-interpolator/spec.md) | Draft, not reviewed | Continue its existing review and clarification workflow. This cascade did not change it. |
| [003-fault-evaluation-performance](003-fault-evaluation-performance/spec.md) | Implementation done; review of 2026-11-26 fixed (T054-T061; spec C-018 to C-021: batch rule, Linux baseline, tracemalloc memory meter, references after master #421) | T030 passed on Linux on 2026-11-26 (`measurements.md`). Open: T031 (docs) and T032 (final checks). |
| [004-matrix-free-directional-constraints](004-matrix-free-directional-constraints/spec.md) | Draft; 005 contract cascade applied; task graph checked | Review the updated plan and tasks. OP1 still requires the quadrature measurements before a default is chosen. |
| [005-coordinate-frame-correctness](005-coordinate-frame-correctness/spec.md) | S1 implemented 2026-11-04 on `feat/005-coordinate-frame-correctness` (17 of 17 tasks; evidence in [verification.md](005-coordinate-frame-correctness/verification.md)); S5 planned 2026-11-05 and revised after review; S6 planned 2026-11-06 and reviewed the same day; maintainer decisions recorded ("Stage S6 design" in plan.md; OP1, OP18, OP19 and OP20 closed; spec clarification C-019 added; OP21 to OP24 have defaults and block no task) | Review and merge the S1 branch. S2 planned and tasked 2026-11-04 (T018 to T031, waves 8 to 13); run spec-orchestrator for S2. S3 planned and tasked 2026-11-05 ("Stage S3 design" in plan.md; OP4 and OP5 closed; T033 to T050, waves 14 to 22; build after S2 merges). S3 is built on `feat/005-s3-frame-persistence` (pull request #397, stacked on #396; 18 of 18 tasks, evidence in verification.md). S3 merged (#397); a follow-up keeps the legacy load backward compatible (pull request #400). S4 planned and tasked 2026-11-05 ("Stage S4 design" in plan.md; OP8 to OP10 have defaults and block nothing; T051 to T068, waves 23 to 31); run spec-orchestrator for S4. S5 planned 2026-11-05 and revised the same day after review and five maintainer answers ("Stage S5 design" in plan.md; OP13 to OP15 closed; OP12, OP16 and OP17 have defaults; OP17 blocks the S5 merge only if a parity file changes); S5 tasked 2026-11-05 (T069 to T088, waves 32 to 42; no open point blocks a task; build after S4 merges). OP1 closed 2026-11-06. S6 tasked 2026-11-06 (T089 to T108, waves 43 to 52; 20 tasks; no open point blocks a task; build after S5 merges). OP3: constant-norm accuracy check. OP2 closed 2026-11-04: the R2/R5 matrix stays in the default pytest run. 7 minor review findings are open (run-state.json). |
| [006-loop-link](006-loop-link/spec.md) | S1 to S3 (stories 1 and 5) implemented 2026-11-07 on `feat/006-loop-link` (37 of 37 tasks, 13 waves; wave and end reviews passed; not merged) | Pull request 406 is open. S5 (stories 2 to 4) planned 2026-11-07 against geoviewer spec 067 ([plan.md](006-loop-link/plan.md), "Design of stage S5"); S5 tasks written 2026-11-07 (T039 to T063; the file has 62 tasks in 19 waves); next: build S5 with the spec-orchestrator skill. S4 (stories 6, 7) planned 2026-11-08 ("Design of stage S4" in plan.md) and tasked 2026-11-08 (T064 to T087) and built except T080, T081, T086 and T087; geoviewer spec 072 (protocol 1.20) answered OP15 on 2026-11-09 and the S4d tasks were rewritten (T088 to T092 added; the file has 91 tasks in 23 waves); next: build the open S4 tasks with the spec-orchestrator skill. |
| [007-native-fault-kernel](007-native-fault-kernel/spec.md) | Draft 2026-11-27, reviewed and clarified 2026-11-27 (C-001 to C-011) | Run spec-planner after spec 003 is merged. The literature review of precomputed displacement maps is in its research.md. |
| [008-model-golden-suite](008-model-golden-suite/spec.md) | Draft 2026-12-02, reviewed and clarified 2026-12-02 (C-001 to C-004) | Build-level golden and analytic cases (recipes of 012), two tolerance tiers, two-engine comparison, examples in CI. Gate for 009 to 011. Depends on 012. Planned 2026-12-02 ([plan.md](008-model-golden-suite/plan.md); OP1 to OP10 have defaults and block no task; OP1: the Laurent2016 generating geometry is not in the repository, so the analytic fold uses the C-003 sine-fold fallback); tasked 2026-12-02 (T001 to T019, 7 waves). Next: build with the spec-orchestrator skill after 012 merges. |
| [009-native-model-evaluation](009-native-model-evaluation/spec.md) | Draft 2026-12-02, reviewed and clarified 2026-12-02 (C-001 to C-007) | Native model core stage 1 (ROADMAP Stage 5): a native model evaluates a built model behind the Python `GeologicalModel`, with revision numbers for changes. Ships in 1.x. Depends on 007 and 008. Planned 2026-12-02 ([plan.md](009-native-model-evaluation/plan.md); starts after pull request 431 (007) merges; OP1 to OP10 have defaults and block no task; OP1: extend `loop-model-core`); tasked 2026-12-02 (T001 to T024, 8 waves; no task blocked). Next: build with the spec-orchestrator skill after 431, 012 and 008 merge. |
| [010-native-model-build](010-native-model-build/spec.md) | Draft 2026-12-02, reviewed and clarified 2026-12-02 (C-001 to C-005) | Native model core stage 2: native build of stratigraphy, fault frames, splays and unconformities, with warm start. Depends on 009. |
| [011-native-folds-and-meshes](011-native-folds-and-meshes/spec.md) | Draft 2026-12-02, reviewed and clarified 2026-12-02 (C-001 to C-005) | Native model core stage 3: tetrahedral meshes, fold constraints and fold solve; the profile fit stays in Python. Depends on 010. |
| [012-complete-model-recipe](012-complete-model-recipe/spec.md) | Draft 2026-12-02, reviewed and clarified 2026-12-02 (C-001 to C-010) | Complete the stage-3 recipe (faults with built-in profiles, abut and splay, folds, unconformities, closed settings lists), explicit relations, YAML (v1 JSON still loads), schema, solved fields in a separate file. First in the order: 012, 008, 009, 010, 011. Planned 2026-12-02 ([plan.md](012-complete-model-recipe/plan.md); OP1 to OP7 have defaults and block no task); tasked 2026-12-02 (T001 to T022, 8 waves). Next: build with the spec-orchestrator skill. |

## Cascade of 005

The accepted coordinate contract keeps modelling observations, reference
geometry, masks, and public queries in world coordinates. Local assembly
and low-level core inputs use the computational frame. Each boundary
converts points and directions once.

Analytic evidence and explicit review may justify corrections to affected
golden results and fingerprints. Unaffected references, numeric bounds,
acceptance tolerances, and performance targets remain unchanged.

The cascade changes documents only. It does not update golden files,
benchmark data, solver code, or the run-state of an implementation.

The matching 003 spec copies in the main checkout and its active worktree
are kept in sync. Its plan and tasks are not copied into the main checkout.
The documentation changes create no whole-spec implementation dependency
between 005 and either target.
