# Release readiness checkpoint — 2026-11-29

Release target: 2026-12-02 00:00 IST. Baseline main 2e51bc83824bbe2eaa01d848e7ffed675facd114, all seven jobs in run 45980070384 confirmed successful. FM02 candidate: geometry and tank models, manometer calculator, cross-language fixtures, browser smoke assertions. See [FM02 ledger](../curriculum/fluid-statics.md) and [reading notes](../research/phase-1-reading-notes-02.md). Candidate hosted CI not yet verified; do not count as merged or complete. Next: verify candidate CI, fix failures, review scope limits and integrate safely, then FM03.

Full 19-phase release at risk: Phase 0 foundation exists but deeper items remain; Phase 1 FM01/FM02 partial, FM03–FM15 planned except existing limited benchmark models. Phases 2–18 have not met their scoped release gates; initial benchmark examples do not establish phase coverage. No external engineering review, certification, deployment or package publication claimed. Keep coverage distinctions and measured evidence; no deadline-driven bypass.

## Integrated checkpoint and remaining FM02 — 2026-11-29

PR #1 commit 04ac7cc25271e851811552e80b3b9fc2626d69a7 passed all seven PR jobs in 46182803878 and push run 46182789939. Merged with expected PR HEAD and verified unchanged main to 4b0f39a46c7c87a8196be44d151f6af48a922809; post-merge run 46184655153 succeeded. Independent numerical reproduction and fresh benchmark in [audit 03](../research/phase-1-reading-notes-03.md); supersedes unverified earlier benchmark evidence.

Next candidate includes general extruded profile pressure integration and moment, two-layer prism clipping, editable manometer path and profile forms, shared fixtures and browser assertions. Candidate CI pending; do not mark complete before verification. Next: verify candidate CI, integrate with expected HEAD; update FM02 scope gate and proceed to FM03 kinematics. Remaining arbitrary 3D geometry and transient sloshing are outside these educational models; keep limitations explicit.
