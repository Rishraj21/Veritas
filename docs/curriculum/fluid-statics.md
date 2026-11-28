# FM02 extended hydrostatics

Sources: [reading log 01](../research/phase-1-reading-notes-01.md), [University of Illinois MechRef statics](https://www.mechref.org/fluid/statics/?origin=coursemenu), [NPTEL IIT Kanpur statics recap](https://archive.nptel.ac.in/content/storage2/courses/112104118/recap/2_recapa.htm), and [Bar-Meir constant bulk modulus](https://eng.libretexts.org/Bookshelves/Civil_Engineering/Fluid_Mechanics_%28Bar-Meir%29/04%3A_Fluids_Statics/4.3%3A_Pressure_and_Density_in_a_Gravitational_Field/4.3.3_Varying_Density_in_a_Gravity_Field/4.3.3.2%3A_Liquid_Phase_Under_Hydrostatic_Pressure). Derivations independently checked in the reading log; no source text copied.

| API | Formula / model | Limits |
|---|---|---|
| pressure_path | sum(-rho*g*dz), also return final pressure | connected static path; constant-density segments, upward dz; no interface jump |
| gas_pressure | p0*exp(-g*dz/(R*T0)*log1p(x)/x), x=L*dz/T0 | ideal gas, constant g/R, linear T, positive absolute pressure and T |
| liquid_pressure_change | -K*log1p(-rho0*g*h/K) | ideal constant K; signed downward h; x<1, not a real-fluid EOS |
| plane_force | A*p_c | fully wetted plane with linear net pressure |
| plane_moment | rho*g*I*sin(theta) | one homogeneous fluid, uniform opposite pressure, downhill first moment |
| pressure_offset | M/F | signed offset from centroid, reject zero resultant |
| floating_fraction | rho_body/rho_fluid | homogeneous fluid, negligible gas buoyancy; equal densities give neutral full submergence, not surface stability |
| metacentric_height | KB-KG+I/V | initial small-angle flotation only, common datum and heel axis |
| translating_pressure_change | -rho*(ax*dx+(g+az)*dz) | rigid translation with constant acceleration, z upward |
| rotation_level_change | omega^2*(r2-r1)*(r2+r1)/(2g) | rigid rotation about vertical axis; no spill/dry floor model |

Scalar operations O(1) storage and work; pressure_path is O(n) time and O(1) auxiliary space via Neumaier compensated accumulation, returns delta separately to preserve small differences against a large absolute pressure. Local Python tracemalloc peaks 576 bytes for 1000 generated zero-height segments and 504 bytes for 100000 (single runs, excludes caller storage and total process RSS). Numerical stress example +1e16, +1, -1e16 Pa returns 1 Pa. Not a guarantee of accurate arbitrary extreme scales; validation rejects nonfinite intermediate floating values, integer overflow may raise.

Tests: 24 Python cases and 19 Node cases passed locally on isolated statics modules (prior repository files were not fully reconstructed). Shared fixtures include independent analytical values, signed cases and invalid domains; earlier reading log contains independent quadrature and ODE verification. Browser catalog integration and live smoke regression included; hosted CI pending. The pressure path is a Python/JS API, not an interactive browser form. General curved forces, layered buoyancy, arbitrary shape moments, partial immersion and tank volume constraints remain pending. All SI; no tagged units or real-fluid property lookup added.

## Geometry and tank checkpoint (2026-11-29; candidate, hosted CI pending)

Added twelve scalar catalog entries with Python equivalents: vertical rectangular partial wetting (force and center from physical top), fully wetted lower-right quarter-cylinder (inward horizontal and upward components, equal atmospheric pressure on opposite side, line of action through circle center), two-layer buoyancy (specified displaced volumes and centroid elevations), three-segment manometer (signed upward elevation changes; common pressure datum; set unused changes to zero), open circular rotating tank (rim, retained/spilled volume, dry floor radius), and open rectangular translating tank (retained volume; horizontal acceleration only).

All quantities SI. Partial gate assumes one constant-density fluid and zero net pressure on dry face; dry gate has zero force and undefined center. Arc orientation is fixed, not a generic curve integrator. For buoyancy supply the geometric intersections with each layer; no automatic body clipping. Tanks have rigid vertical sides, flat floor, uniform density, open top, steady equilibrium, no transient slosh or surface tension. Initial depth must not exceed wall height. Spilled fluid cannot be recovered by deceleration; models evaluate from the stated initial liquid volume. Empty cylinder has full dry-floor radius. No tagged quantities.

See [reading and numerical audit 02](../research/phase-1-reading-notes-02.md). Shared fixture and browser smoke additions are committed as candidate tests, not claimed passed until CI. Remaining scope: generic curved surface integration, arbitrary shape/layer clipping and general manometer editor beyond three segments; decide whether necessary under approved scoped coverage before FM02 gate.

## Follow-up: general profile and manometer (candidate)

First geometry batch merged as 4b0f39a46c7c87a8196be44d151f6af48a922809 after all seven jobs passed in PR run 46182803878. Main run 46184655153 also succeeded. This second candidate adds:

- polyline_load(points,rho,width,g): directed x,z points in m, extruded at fixed width; fluid on right, z=0 free surface; force components N and signed moment xFz-zFx in N m about origin. Clips dry segments; exactly integrates linear pressure and its moment on each straight segment. O(n) time, O(1) auxiliary workspace in API, compensated accumulation. Curved approximation converges with geometric refinement; not arbitrary 3D, multiple fluid surfaces, or a CAD mesh importer. Close a contour explicitly. Reversing vertices reverses the side and signs. Self-intersection/solid geometry validity is caller responsibility.
- prism_buoyancy and prism_buoyancy_center: constant horizontal cross-sectional area, two stable uniform liquid layers; free surface z=0 and interface z=-H; clip bottom/top to each layer. Center is density-weighted displaced centroid elevation, not a unique point on vertical force line. No arbitrary 3D body intersections.
- Interactive manometer editor accepts up to 100 signed segments and displays both delta and final pressure; the underlying API remains streaming and unrestricted. Profile editor accepts up to 10,000 points. Explicit bounds are UI limits, not physics.
- Seven shared profile fixtures, six prism fixtures, invalid tests, real browser smoke assertions. See [audit 03](../research/phase-1-reading-notes-03.md). Hosted verification of this candidate pending. For scoped introductory FM02 the remaining limitations are documented above; no claim of arbitrary geometry support. FM03 is next after CI.
