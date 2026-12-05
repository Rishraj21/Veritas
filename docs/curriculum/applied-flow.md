# Applied flow calculations

The **Flow calculations** link on the laboratory home page opens 31 SI calculations. Each form gives its assumptions, input units and output units. Python also supports arbitrary series/parallel groups, piecewise-linear pump curves, three-dimensional local balance diagnostics, transient plane Couette flow and covariance matrices. The scope below applies to this candidate.

## Internal flow and pipe systems

Use `veritas.fluids.internal_flow`. Circular and parallel-plate solutions assume steady, fully developed, constant-property Newtonian laminar flow and no slip. Enter the full gap between plates. Inlet minus outlet pressure and the plate driving gradient −dp/dx are signed. The circular profile returns velocity at radius r, mean velocity, discharge and the fluid shear component τᵣₓ at the wall. For positive discharge that component is negative. The original three benchmark IDs use these same Python functions through the unit-aware verification interface.

| Functions | Returned quantities and governing equations |
|---|---|
| `pipe_flow`, `pipe_profile`, `laminar_pressure_drop` | Q = πR⁴Δp/(8μL), u = 2Ū(1−r²/R²), τᵣₓ(R) = −ΔpR/(2L). The inverse accepts signed Q. |
| `couette_flow`, `plane_poiseuille` | u = Uwall y/h and u = (−dp/dx)y(h−y)/(2μ). Positions must lie between the walls. |
| `hydraulic_diameter` | 4A/P using wetted perimeter. A noncircular laminar duct needs its own friction relation. |
| `darcy_factor` | Circular pipe, f = 64/Re below 2300. Turbulent Colebrook uses x + 2 log₁₀(ε/(3.7D) + 2.51x/Re) = 0, x = 1/√f. Returns f, absolute residual and iterations. |
| `pipe_losses` | Major and minor head magnitudes f(L/D)V²/(2g) and ΣKV²/(2g). Fanning factor is f/4. Supply K for the specified velocity reference. |
| `quadratic_pipes` | Input flow Q and positive fixed coefficients in s²/m⁵, with ΔH = RQ\|Q\|. Series pipes share flow and add head differences. Parallel branches share head difference and split flow in proportion to 1/√R. Returns branch flows, equivalent R and signed ΔH. |

Colebrook uses bisection on the monotone inverse-square-root residual. It supports 4000 ≤ Re ≤ 10⁸ and 0 ≤ ε/D ≤ 0.05. Transitional flow is rejected. These are the implemented operating bounds. Pipe loss coefficients, roughness and fluid properties come from the caller. The fixed-resistance utility assumes immutable coefficients at the operating point. [Liburdy, *Intermediate Fluid Mechanics*, viscous flows](https://eng.libretexts.org/Bookshelves/Civil_Engineering/Intermediate_Fluid_Mechanics_(Liburdy)/08:_Introduction_to_Viscous_Flows) · [Ahmari and Kabir, energy losses in pipes](https://eng.libretexts.org/Bookshelves/Mechanical_Engineering/Applied_Fluid_Mechanics_Lab_Manual_(Ahmari_and_Kabir)/01:_Lab_Manual/01.4:_Experiment_4:_Energy_Loss_in_Pipes)

## Measurement, external flow, machines and channels

Use `veritas.fluids.applications`. Supply pressure in Pa, SI fluid properties, lengths in m and gravity in m/s².

| Functions | Method and applicability |
|---|---|
| `pitot_speed`, `differential_meter` | Ideal Pitot speed √(2Δp/ρ). For a horizontal incompressible differential meter, Q = Cd A₂√[2Δp/(ρ(1−β⁴))], β = d₂/d₁ < 1. As β approaches one, geometry error becomes important. |
| `rectangular_weir` | Q = (2/3)Cd b√(2g)h³ᐟ², free aerated nappe, negligible approach velocity, effective width and upstream head relative to crest. Supply a coefficient calibrated for the device and head range. |
| `force_from_coefficient` | Signed force = CρV²A/2. The coefficient and reference area must use matching conventions. |
| `stokes_settling` | For an isolated rigid sphere, the buoyancy-corrected weight balances 3πμdV. Downward is positive, lighter particles rise. Rejects predicted Re > 0.1. |
| `blasius_plate` | Smooth zero-pressure-gradient laminar plate. Local and average skin-friction coefficients 0.664/√Reₓ and 1.328/√Reₓ. Displacement and momentum thicknesses 1.7208x/√Reₓ and 0.6641x/√Reₓ. The form uses 10⁴ to 5×10⁵ and assumes the flow is laminar. |
| `machine_power`, `affinity_ratio`, `euler_work` | Hydraulic power ρgQH in W. Divide by η for pump shaft input, multiply by η for turbine shaft output. At fixed diameter with similar operation and efficiency, speed ratio k gives Q, H and power ratios k, k² and k³. Signed rotor work into fluid is U₂Vθ₂−U₁Vθ₁ in J/kg. |
| `operating_point`, `pump_curve_intersections` | Intersect H₀−KpQ² and Hs+KsQ² for nonnegative Q, or supply two piecewise-linear head curves. The sampled API returns isolated roots and coincident intervals in m³/s over their common range. The caller determines curve validity and stability. |
| `suction_head` | Available NPSH at the pump suction datum = (pabs−pv)/(ρg) + V²/(2g). Manufacturer NPSH required is separate input data for design. |
| `manning_flow`, `normal_depth` | Rectangular uniform flow, Q = AR²ᐟ³√S/n, R = by/(b+2y). Depth inversion returns iterations and absolute discharge residual divided by requested Q. Supply a maximum depth that brackets the root. |
| `rectangular_channel`, `jump_depth` | Per-width flow q. Fr = (q/y)/√(gy), E = y+q²/(2gy²), yc = (q²/g)¹ᐟ³, y₂/y₁ = (√(1+8Fr₁²)−1)/2 for a supercritical inflow. Jump assumes hydrostatic end sections on a horizontal bed. |
| `gradually_varied_slope` | Local derivative dy/dx = (S₀−Sf)/(1−Fr²) with Manning friction. Rectangular prismatic channel, positive downstream coordinate, bed slope positive downward. Rejects \|1−Fr²\| < 10⁻⁸. |

References cover section-level equations. Device calibration, transition and surface condition remain specific to the application. [USBR, differential head flowmeters](https://www.usbr.gov/tsc/techreferences/mands/wmm/chap14_03.html) · [USBR, thin-plate weirs](https://www.usbr.gov/tsc/techreferences/mands/wmm/chap02_09.html) · [Princeton, sphere drag experiment](https://kirkmcd.princeton.edu/examples/ph101_2012/Labs/PHY101_2012_Lab_Manual.pdf) · [Blasius reference review](../research/phase-1-reading-notes-02.md) · [DOE, pump system equations](https://betterbuildingssolutioncenter.energy.gov/sites/default/files/attachments/BP_Pump%20Systems_Info%20Card_Final.pdf) · [DOE, pump suction and NPSH](https://www.energy.gov/sites/default/files/2026-04/DOE-HDBK-1018-93_VOL1.pdf) · [HEC-RAS hydraulic reference](https://www.hec.usace.army.mil/software/hec-ras/documentation/HEC-RAS%20Hydraulic%20Reference%20Manual-v6.4.1.pdf) · [MIT, gradually varied flow](https://ocw.mit.edu/courses/1-060-engineering-mechanics-ii-spring-2006/fcd9766c90f5a533de96c18c587dd706_lecture30.pdf)

## Gas dynamics

Use `veritas.fluids.gas_dynamics`. These models assume one-dimensional, calorically perfect gas flow with constant γ > 1. `isentropic` returns T/T₀, p/p₀ and ρ/ρ₀. `area_ratio` evaluates A/A*. `area_mach` takes either `"subsonic"` or `"supersonic"` and solves in log Mach space over 10⁻⁸ ≤ M ≤ 50. Both branches meet at A/A* = 1. Nearby area errors can cause large Mach errors. The result includes the log-area residual and iterations. `choked_flux` returns kg/(m² s) from absolute stagnation conditions, specific gas constant and γ. `normal_shock` requires upstream M > 1 and returns downstream Mach, static pressure, density and temperature ratios, and stagnation-pressure recovery. Each shock ratio is downstream divided by upstream. [NASA isentropic relations](https://www.grc.nasa.gov/www/BGH/isentrop.html) · [NASA normal shock relations](https://www.grc.nasa.gov/www/BGH/normal.html)

## Differential balances and uncertainty

`veritas.fluids.differential` evaluates local mass residual ∂ρ/∂t + u·∇ρ + ρ∇·u, tensile-positive stress −pI + μ(J+Jᵀ), and momentum residual ρ(a−b)+∇p−μ∇²u. J is row-major with Jᵢⱼ = ∂uᵢ/∂xⱼ. Supply derivatives and body acceleration in SI. The Cauchy stress model uses a divergence-free gradient. For the constant-viscosity momentum equation, check continuity independently. The browser includes planar mass continuity. The Python transient Couette solver reuses the tridiagonal diffusion implementation for ∂u/∂t = ν∂²u/∂y², a fixed gap, and constant wall speeds. Run `python examples/couette_refinement.py` to reproduce the decaying-mode comparison. [Liburdy, viscous flows](https://eng.libretexts.org/Bookshelves/Civil_Engineering/Intermediate_Fluid_Mechanics_(Liburdy)/08:_Introduction_to_Viscous_Flows)

`veritas.math.independent_uncertainty` combines signed sensitivities times standard uncertainties by root sum of squares. `correlated_uncertainty` accepts a full covariance matrix in the inputs' product units. It normalizes by the input standard deviations and factors the correlation matrix with diagonal pivoting. It checks symmetry, zero-variance rows and positive semidefiniteness to floating-point tolerance. The full check uses O(n³) time and O(n²) space. The browser supports two correlated inputs. Results are first-order standard uncertainties in the output unit. Finite numerical residuals and physical uncertainty have different meanings. [NIST TN 1297, Appendix A](https://www.nist.gov/pml/nist-technical-note-1297/nist-tn-1297-appendix-law-propagation-uncertainty)

```python
from veritas.fluids.internal_flow import darcy_factor
from veritas.fluids.gas_dynamics import area_mach
from veritas.math import correlated_uncertainty

print(darcy_factor(100_000, 0.001)["darcy"])   # 0.0221745...
print(area_mach(1.6875, "supersonic")["mach"])  # 2
print(correlated_uncertainty([1, -1], [[4, 4], [4, 4]]))  # 0
```

## Verification

The reference fixtures use hand-evaluable inputs. Python and browser tests cover the same signed examples and physical limits. Additional Python tests integrate the circular velocity profile, check shock mass, momentum and total enthalpy, compare sequent-depth momentum, verify coincident pump-curve intervals and exercise singular and indefinite covariance matrices. The Couette example refines space and time together. Its maximum velocity errors on 10, 20, 40 and 80 cells were 1.00415×10⁻³, 2.50199×10⁻⁴, 6.24974×10⁻⁵ and 1.56211×10⁻⁵ m/s, with observed orders 2.0048, 2.0012 and 2.0003.

Additional local comparisons used SciPy Brent solves in f and Mach directly. The maximum relative differences across 60 Colebrook cases and 120 area/Mach cases were 4.1×10⁻¹³ and 7.3×10⁻¹⁴, respectively (rounded upward). On 200 seeded covariance matrices constructed as AAᵀ, propagated uncertainties agreed with the direct norm of JA to 1.4×10⁻¹⁴ in absolute units. These are synthetic mathematical checks. No experimental or field calibration data were used.
