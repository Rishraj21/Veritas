# Phase 1: introductory fluid mechanics coverage plan

## Source strategy

See the [Phase 1 research bibliography and topic evidence map](../research/phase-1-fluid-mechanics-sources.md) for the reviewed books, source access levels, technical references, model inventory and verification gates.

Use the following publisher/course outlines to define breadth, then read accessible full chapters and independent references before implementing individual equations. These are coverage references, not a claim of full-text review.

- Fox and McDonald's Introduction to Fluid Mechanics, 10th ed. (Wiley): https://www.wiley.com/en-us/shop/general-introductory-mechanical-engineering/fox-and-mcdonald%27s-introduction-to-fluid-mechanics-10th-edition-p-9781119603764
- Munson, Young and Okiishi's Fundamentals of Fluid Mechanics, 9th ed. (Wiley): https://www.wiley.com/en-us/munson-young-and-okiishi%27s-fundamentals-of-fluid-mechanics-9th-edition-p-9781119686538
- Genick Bar-Meir, Basics of Fluid Mechanics (open textbook record): https://mds.marshall.edu/oa-textbooks/69/
- MIT OCW 2.06 Fluid Dynamics: https://ocw.mit.edu/courses/2-06-fluid-dynamics-spring-2013/
- NASA Glenn verification guidance: https://www.grc.nasa.gov/www/wind/valid/tutorial/tutorial.html

## Coverage ledger (proposed families, not exhaustive equation list)

| ID | Family | Planned calculator/model coverage | Status |
|---|---|---|---|
| FM01 | Properties and dimensions | Density, specific weight/gravity/volume, Newtonian shear, dynamic/kinematic viscosity, bulk modulus, compressibility, surface tension, Laplace pressure, capillary rise, dimensionless groups | Partial: scalar property models implemented; local and hosted CI passed at ed4bfc8 |
| FM02 | Hydrostatics | Hydrostatic pressure, gauge/absolute pressure, layered fluids, manometers, plane forces and centers of pressure, curved surface components, buoyancy, flotation, metacentric height, rigid-body acceleration/rotation | Partial: pressure, head, buoyancy, pressure paths, compressible hydrostatics, planar force/moment, flotation and rigid acceleration/rotation implemented; geometry/tank/manometer and general profile/prism clipping/editable manometer merged; PR #2 all seven jobs passed (46184901151), post-merge CI unconfirmed; arbitrary 3D clipping outside implemented scope |
| FM03 | Kinematics | Velocity and acceleration fields, material derivatives, divergence, vorticity, circulation, strain-rate tensor, streamfunction, streamline integration | Candidate: Cartesian local diagnostics, affine field, quadratic streamfunction, polygon circulation, fixed RK4 tracing; shared fixtures and browser tests; PR #3 merged, seven candidate CI jobs passed |
| FM04 | Integral balances | Mass flow, continuity, momentum forces on nozzles/bends/jets, reaction, torque, mechanical energy, shaft power, control-volume sign conventions | Core uniform-port fluxes, pressure forces/moments, mechanical head and shaft power merged; PR #4 CI 46338027897 seven jobs passed. Reaction/storage helpers and UI merged via PR #6; seven jobs passed |
| FM05 | Inviscid flow | Euler and Bernoulli relations with assumptions, stagnation pressure, hydraulic/energy grade lines, ideal flow elements and superposition | Implemented in Python/JS; cylinder and Bernoulli UI, shared fixtures; PR #6 merged after seven CI jobs passed |
| FM06 | Dimensional analysis | Reynolds, Froude, Mach, Weber, Euler, Strouhal, cavitation number, Buckingham Pi via rank/nullspace, model scaling | [Python and browser calculators, exact Pi basis, equal-Re and equal-Fr speed ratios](fluid-similarity.md) |
| FM07 | Laminar internal flow | Pipe/plane Poiseuille and Couette profiles, mean/max velocities, flow and pressure drop, wall shear, hydraulic diameter, entrance length estimates | Implemented circular-pipe and plane profiles, flow/pressure inversion, wall shear and hydraulic diameter. Entrance-length correlations remain open. |
| FM08 | Pipe systems | Darcy-Weisbach, Darcy/Fanning distinction, minor loss, friction factors, Colebrook root solver, roughness and range checks, series/parallel networks, pump-system intersections | Implemented Darcy/Colebrook, major/minor losses and fixed-resistance series/parallel groups. General flow-dependent network solver remains open. |
| FM09 | Flow measurement | Pitot, Venturi, orifice, nozzle, discharge coefficients, uncertainty, weirs and flumes | Implemented ideal Pitot, calibrated differential-pressure and sharp-crested rectangular-weir models. Flumes, submerged weirs and device-specific calibration remain open. |
| FM10 | External flows | Boundary-layer thicknesses, momentum/displacement thickness, laminar/turbulent skin friction within ranges, drag, lift, Stokes flow and terminal velocity | Implemented coefficient forces, Stokes sphere terminal velocity and laminar flat-plate friction/thicknesses. Turbulent plate correlations and arbitrary profiles remain open. |
| FM11 | Hydraulic machines | Pump and turbine power, efficiencies, head, affinity laws, Euler turbomachinery equation, specific speed conventions, NPSH, cavitation limits | Implemented pump/turbine power, Euler work, affinity, NPSHA and quadratic or sampled pump/system curves. Specific speed and manufacturer data remain open. |
| FM12 | Open-channel hydraulics | Hydraulic radius, Manning/Chezy, specific energy, critical/normal depth, Froude, hydraulic jump, gradually varied flow | Implemented rectangular Manning discharge/normal depth, specific energy, critical depth, jumps and local GVF gradient. Full GVF profiles and general sections remain open. |
| FM13 | Introductory gas dynamics | Ideal-gas properties, sound speed, Mach, stagnation state, isentropic area/Mach, choking, normal shocks; pull forward needed thermodynamics | Implemented static-to-total ratios, both area/Mach branches, choking flux and normal shock recovery. Constant caloric properties only. |
| FM14 | Differential flow and numerical bridge | Conservation PDEs, stress tensor, canonical exact solutions, simple discretizations, verification examples; general Navier-Stokes is not a scalar calculator | Implemented 3D local continuity, Newtonian stress, momentum residuals and transient plane Couette diffusion with refinement. Full pressure–velocity coupling remains open. |
| FM15 | Measurements and uncertainty | Propagation of measurement uncertainty, sensitivity, residuals, error norms, applicability and verification | Implemented independent and correlated first-order standard uncertainty, with a two-input browser form. Nonlinear propagation and external validation remain open. |

## First implementation batch

Start with properties and statics: density/specific weight/volume, dynamic/kinematic viscosity, shear stress, bulk modulus, surface-tension pressure jump, capillary rise, pressure versus depth, pressure head, layered columns, buoyancy and planar hydrostatic forces. Separate signed conventions from magnitudes; reject invalid absolute pressures only when the model specifically requires them. Support SI values and explicitly tagged quantities.

## Tracking

For each equation, add a ledger entry with identifier, source section, formula, domain limits, API name, reference example, test path, review status. Do not infer that an entire chapter is complete because one equation is implemented. Equivalent rearrangements should generally reuse the same physical model, and implicit inversions should report residual and convergence instead of hiding failure.

Use independent formulas and original explanations. Do not reproduce proprietary property tables, figures or worked examples without rights. When a physical property library is necessary, use a vetted backend with documented license, version, valid ranges and uncertainty.

See [FM01 and initial FM02 equation ledger](fluid-properties.md) for reference sources, formulas, assumptions and tests.

See [hydrostatics equation ledger](fluid-statics.md) for the extended FM02 models and remaining limitations.

See [FM03 equation ledger](fluid-kinematics.md).

See [FM04/FM05 equation ledger](fluid-balances-inviscid.md).

See the [applied flow model guide and verification results](applied-flow.md) for FM07–FM15.
