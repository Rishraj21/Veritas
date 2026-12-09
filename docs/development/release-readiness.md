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

## FM04 completion candidate and FM05 — 2026-11-30

Main bf06813a76651efb0de9e758b6e2efce3d7bef1b confirmed; PR #4 candidate run 46338027897 had all seven successful jobs. Merge-SHA workflow list empty. Added FM04 reaction/storage residual API and browser form including head/power; FM05 ideal pressure, stagnation, grade, Torricelli, Euler gradient, potential elements/superposition and cylinder point evaluation, with shared independent references and browser smoke additions. [Reading and measured prototype evidence](../research/phase-1-reading-notes-06.md). Candidate hosted CI pending. Separate open PR #5 changes FM03 documentation; this candidate does not modify that file or merge it. Next: verify this candidate, address CI failures first, integrate with expected HEAD, then FM06 dimensional analysis and FM07 laminar internal-flow refactor. Full 19-phase release remains seriously at risk; preserve coverage limits and avoid claiming completion. No deployment or external review.

## Applied flow candidate — 2026-12-03

This branch builds on the FM04/FM05 candidate from PR #6 (24e76fe, all seven PR jobs passed) and includes FM06 dimensional analysis. The [applied flow model guide](../curriculum/applied-flow.md) covers the implemented FM07–FM15 subset, model assumptions and independent checks. Legacy pipe and plate benchmarks now share the domain functions. All-new calculations run locally. The [fluid coverage ledger](../curriculum/fluid-mechanics.md) identifies outstanding work for each family.

The 19-subject roadmap remains open. The Phase 0/1 candidate is suitable for review as educational software. Phases 2–18 have individual baseline examples in a few subjects and have not met their subject release gates. Publishing a proposed change does not issue a package release or establish experimental validation.

## Planar mechanics candidate

The fluid candidate passed all seven PR checks on commit a00900c. The follow-up adds planar truss analysis, composite area properties, contact, particle motion and linear-elastic beam and stress calculations. Mechanics phases 2 and 3 have partial implementations. The [model guide](../curriculum/planar-mechanics.md) lists limits and outstanding topics. Phases 4–18 still require subject-level implementation and verification.

## Thermal candidate

The mechanics commit passed its PR checks at b60d191. The follow-up adds initial phase 4 and 5 implementations for ideal gases, an air-standard power cycle and sensible heat exchangers. See the [thermal model guide](../curriculum/thermal.md) for equations and limits. Phases 0–5 still have documented gaps. Phases 6–18 remain on the roadmap, alongside existing individual numerical demonstrations.

## Introductory CFD and FEA candidate

The thermal commit passed its PR checks at a7a07f8. Phase 6 now includes conservative steady one-dimensional scalar transport. Phase 7 includes a two-node axial bar finite element with heterogeneous properties and multiple prescribed displacements. Python and browser checks exercise reference solutions, conservation, constraints and grid refinement. The [field solver guide](../curriculum/intro-field-solvers.md) records the tested scope. Phases 0–7 have partial implementations. Phases 8–18 retain their existing roadmap status.

## Integrated phases 0–7 and Phase 8 candidate — 2026-12-10

PR #7 at 646aad0fb7a9ead4f2bfe738acb45a92791b807d passed seven hosted jobs in 47559614119. Retargeted to main after verifying main 79c8a7bdc0cef839931e8c8eefccd83abd4aa065 had identical tree to previous PR base 24e76fe3d04bd311bf2d2fd0d6da324c122d5be9. Merged as 807f71a23db3d3572d6f07e8a4db650078fe1298; merge tree identical to tested candidate; no merge-SHA workflow returned at check. Phases 0–7 partial and integrated. Deadline missed; no full release. Phase 8 candidate adds exact viscous SDOF free/step/impulse, harmonic and base/force transmissibility, logarithmic decrement and browser plot. [Derivation, source review, limitations and prototype measurements](../curriculum/vibrations.md). Production CI pending. Next verify candidate, complete modal/continuous vibration scope and proceed to control systems. No external deployment or review.

## Two-mass modal candidate — 2026-12-10

Based on Phase 8 SDOF commit 477aab8 (PR CI run 48416223636 successful). Added two-DOF modes, undamped free response and Rayleigh-damped harmonic response with Python/JS tests, browser calculator and [model ledger](../curriculum/modal-analysis.md). Local 300-case independent Python comparisons and 300 JavaScript physical checks passed; hosted integration and live UI verification pending. Phase 8 partial; general MDOF, continuous vibration and phases 9–18 remain open. Deadline missed; no release claim.

## Dense MDOF candidate — 2026-12-10

PR #9 head b078d4c passed hosted workflow 48417693397. Added bounded dense modal analysis (positive diagonal masses, symmetric stiffness), browser Jacobi solver, optional NumPy reference, undamped free and Rayleigh-damped harmonic response, JSON browser calculator, regression and smoke tests. 120 manufactured JS cases, sizes 2–16, passed eigenvalue, residual, orthogonality, energy and dynamic stiffness checks in sandbox. See [MDOF guide](../curriculum/mdof.md). Python reference and hosted integration not yet verified; 64-DOF boundary test added but not yet run. Phase 8 partial; continuous structures and remaining vibration topics open. Next: continuous strings, rods and beams, then Phase 9. No merge or release claim.

## Continuous-member vibration candidate — 2026-12-10

Added closed-form string, axial-rod and torsional-shaft wave modes, plus Euler–Bernoulli beam frequencies/mode shapes for simply-supported, cantilever, fixed-fixed and free-free boundaries. Free-free rigid-body modes are explicit. Python and browser JavaScript implementations, analytical regression tests, browser JSON calculator and research guide added. Research reviewed IIT/IISc NPTEL, A.F. Bower Applied Mechanics of Solids and MIT OCW 2.003SC. New candidate CI and Playwright smoke pending; no physical experiment or external engineering review claimed. Limits: uniform members, linear small-amplitude vibration, no damping/attachments/foundation; Euler–Bernoulli neglects shear and rotary inertia.

## Verification correction — MDOF PR #11

GitHub Actions runs 48418861539 and 48418845924 (pull_request) and 48418838369 (push) all completed successfully. Job steps confirm pytest on standard Python 3.10–3.13 and accelerated Python 3.10/3.13, Node browser tests and Playwright Chromium smoke. The 64-DOF regression and MDOF browser smoke were included. PR #11 remains open and unmerged; main remains unchanged.

## Continuous-member vibration verification — 2026-12-10

Candidate code commit `de2913fb0f6a31ccde087dac76ee0c24b5bafd84` passed all seven jobs in GitHub Actions PR run [48424485119](https://github.com/Rishraj21/Veritas/actions/runs/48424485119): standard Python 3.10–3.13, accelerated Python 3.10/3.13, Node browser regression tests and Playwright Chromium smoke. The initial browser smoke run [48423961883](https://github.com/Rishraj21/Veritas/actions/runs/48423961883) failed only on an incorrect home-link selector; corrected to the actual `Laboratory home` link and verified on the successful run. PR #12 remains open and unmerged, stacked on PR #11. Main remains at `807f71a23db3d3572d6f07e8a4db650078fe1298`. No physical test, external engineering review, release or deployment claimed.

## Phase 9 control-systems candidate — 2026-12-10

Created a stacked candidate branch after confirming both Phase 8 continuous-vibration PR runs completed successfully. Initial scope is continuous-time, proper, real-coefficient SISO transfer functions of first or second order: normalized polynomial coefficients, closed-form poles/zeros, controllable companion realization, first/second-order Routh classification, constant scalar negative feedback, RK4 zero-state step/impulse response, and logarithmic frequency response. Added matching Python and browser implementations, analytical regression tests, browser calculator and [control-systems guide](../curriculum/control-systems.md). CI and Playwright smoke are pending. No higher-order/MIMO/discrete systems, PID, controllability/observability, root locus, physical validation or external engineering review claimed. Phase 9 remains partial.

## Phase 9 control-systems verification — 2026-12-10

Final candidate head `9179ae04a111244be717ce9637c6f12ea77b2e51` passed all seven jobs in both PR run [48426622270](https://github.com/Rishraj21/Veritas/actions/runs/48426622270) and push run [48426612831](https://github.com/Rishraj21/Veritas/actions/runs/48426612831): standard Python 3.10–3.13, accelerated Python 3.10/3.13, Node browser regression tests and Playwright Chromium smoke. The first Python run exposed an incorrect relative import; corrected to reuse `veritas.math._validation`. A subsequent smoke run exposed a home-link label mismatch on the continuous-vibration page; corrected the selector to `Numerical laboratory`. The final PR and push runs include both fixes and passed. PR #13 remains open and unmerged, stacked on the Phase 8 continuous-vibration branch. No physical validation, external engineering review, release or deployment claimed. Phase 9 remains partial.

## Phase 9 state-space structural-analysis increment — 2026-12-10

Added a generic continuous-time SISO state-space model API for 1–6 states, accepting A (n×n), B (n×1), C (1×n), D (scalar). The library constructs controllability `[B AB ... A^(n-1)B]` and observability `[C; CA; ...; CA^(n-1)]` matrices and reports numerical ranks/full-rank Boolean tests using scaled partial-pivot elimination with explicit tolerance. Python and JavaScript implementations, API tests, browser regression coverage and a browser input panel are included. Candidate head `35e07f738bd4c613cd07ec0d5947fc17debe8dd2`; hosted run [48427602077](https://github.com/Rishraj21/Veritas/actions/runs/48427602077) is in progress at ledger update time. Earlier CI attempts exposed literal escaped-newline syntax errors in exports and browser test imports; both were corrected in the current candidate. No passing result is claimed until current-head CI finishes.
