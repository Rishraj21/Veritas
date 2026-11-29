# FM03 kinematics — candidate 2026-11-30

APIs: Python veritas.fluids.kinematics; browser web/kinematics.mjs. Research and independent benchmark: [audit 04](../research/phase-1-reading-notes-04.md).

| Model | Equations, inputs and outputs |
|---|---|
| material_derivative | Given u (m/s), scalar spatial gradient (property units/m), local derivative (property units/s), return local+u·grad in property units/s. |
| diagnostics | J_ij=du_i/dx_j in 1/s, row-major 9 components; local vector in m/s². convective=J*u; acceleration=local+convective; divergence=trace(J); vorticity=(J_zy-J_yz,J_xz-J_zx,J_yx-J_xy); strain=(J+Jᵀ)/2; spin=(J-Jᵀ)/2, not angular velocity vector. All rates 1/s except accelerations. |
| affine_field | u=b+J*x+c*t; x in m, t in s; returned callback accepts (x,t). Valid globally as a prescribed mathematical field, not necessarily a physical solution of momentum equations. |
| streamfunction_2d | psi=c+a*x+b*y+q*x²+r*x*y+s*y² (m²/s); coefficient units follow the powers. u=psi_y, v=-psi_x; w=0; J from exact derivatives. Divergence identically zero. |
| circulation | Closed polygon, right-hand orientation, closing edge implicit. Trapezoid of endpoint velocities dotted with displacement (m²/s). Exact for affine field along straight edges; otherwise a quadrature approximation. Does not validate polygon simplicity or interpolation error. |
| trace | dx/ds=u(x,t0) (streamline, frozen) or dx/dt=u(x,t) (pathline). Fixed-step classical RK4, signed nonzero time increment; output flat xyz samples including seed. No division by horizontal velocity or normalization by speed. Stagnation gives stationary streamline. Smooth field required. Step refinement essential; stiff fields, singularities, discontinuities, boundary events, arbitrary curved coordinates and error-controlled adaptive trajectories not provided. |

Finite SI values only; no automatic dimensional conversion or differentiation of user expressions. API accepts arbitrary velocity callback for tracing; browser form supports affine fields only. Bounded to 100000 steps in API, 10000 in UI; typed Float64 output in browser, 24*(steps+1) bytes excluding auxiliary objects. O(n) time and output for trajectory, constant working storage. Scalar/tensor operations O(1). Polygon circulation stores its inputs O(n). No mandatory runtime dependencies.

Browser form currently reports final position and diagnostics, not interactive path plotting or a general expression editor. Direct callable streamfunction and circulation APIs with shared tests, no dedicated UI yet. Candidate tests: tests/kinematics_cases.json, tests/test_kinematics.py, tests/kinematics.test.mjs (imported from existing statics test entry), tests/browser_smoke.py. Hosted CI not yet verified; no external review or experiment. Next: verify CI, add targeted usability/validation gaps if release-critical, then FM04 integral balances.
