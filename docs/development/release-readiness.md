# Release readiness checkpoint — 2026-11-29

Release target: 2026-12-02 00:00 IST. Baseline main 2e51bc83824bbe2eaa01d848e7ffed675facd114, all seven jobs in run 45980070384 confirmed successful. FM02 candidate: geometry and tank models, manometer calculator, cross-language fixtures, browser smoke assertions. See [FM02 ledger](../curriculum/fluid-statics.md) and [reading notes](../research/phase-1-reading-notes-02.md). Candidate hosted CI not yet verified; do not count as merged or complete. Next: verify candidate CI, fix failures, review scope limits and integrate safely, then FM03.

Full 19-phase release at risk: Phase 0 foundation exists but deeper items remain; Phase 1 FM01/FM02 partial, FM03–FM15 planned except existing limited benchmark models. Phases 2–18 have not met their scoped release gates; initial benchmark examples do not establish phase coverage. No external engineering review, certification, deployment or package publication claimed. Keep coverage distinctions and measured evidence; no deadline-driven bypass.

## Integrated checkpoint and remaining FM02 — 2026-11-29

PR #1 commit 04ac7cc25271e851811552e80b3b9fc2626d69a7 passed all seven PR jobs in 46182803878 and push run 46182789939. Merged with expected PR HEAD and verified unchanged main to 4b0f39a46c7c87a8196be44d151f6af48a922809; post-merge run 46184655153 succeeded. Independent numerical reproduction and fresh benchmark in [audit 03](../research/phase-1-reading-notes-03.md); supersedes unverified earlier benchmark evidence.

Next candidate includes general extruded profile pressure integration and moment, two-layer prism clipping, editable manometer path and profile forms, shared fixtures and browser assertions. Candidate CI pending; do not mark complete before verification. Next: verify candidate CI, integrate with expected HEAD; update FM02 scope gate and proceed to FM03 kinematics. Remaining arbitrary 3D geometry and transient sloshing are outside these educational models; keep limitations explicit.

## FM03 candidate — 2026-11-30

PR #2 candidate 14aa4de230c26b4bdf5eda3051c3dc4442448ac6 passed all seven jobs in 46184901151; merged with expected head into 4760635c4ce61fb946fe7114e55e3f89dfd75236. Post-merge workflow not yet independently confirmed. FM02 educational geometry scope is integrated; arbitrary 3D clipping and transient slosh remain limitations. New FM03 candidate implements Cartesian diagnostics, affine velocity, scalar material derivative, quadratic streamfunction, polygon circulation and fixed-step RK4 with affine browser form. Independent audit and prototype speed/memory comparisons in [audit 04](../research/phase-1-reading-notes-04.md). Shared analytical fixtures, refinement and invalid cases, browser tests added; candidate actual hosted CI pending. Next concrete task: verify candidate CI and main, fix any failures, integrate safely, then FM04 mass/momentum/energy balances. General field editor/path plot and adaptive trajectory control not implemented. Deadline remains severely at risk; no claims of wider-phase completion.

## FM04 candidate — 2026-11-30
FM03 merged at d2871eb47a0cfddb0fc734b51874db185fc2478c; verified seven successful jobs in 46307796592; no workflow returned for merge SHA itself. FM04 uniform-port mass/momentum/angular flux, pressure force/moment, mechanical head and shaft power candidate with shared fixtures and source notes 05. No local execution or performance measurement claimed. Next: verify candidate CI, add UI and benchmark, complete reaction/storage helpers before FM05. Full release scope remains incomplete.
