# FM06 dimensional analysis

Use the fluid calculator menu for the seven dimensionless groups and two model speed ratios. The Buckingham Pi form sits below that menu. Python exposes the same calculations through `veritas.fluids.similarity`.

| Python function and browser calculator ID | Definition | Convention |
|---|---|---|
| `reynolds(rho, speed, length, mu)` | ρUL/μ | Dynamic viscosity in Pa·s |
| `froude(speed, length, gravity)` | U/√(gL) | Unsquared Froude number. For open channels choose the hydraulic depth appropriate to the problem. |
| `mach(speed, sound_speed)` | U/a | Supply local sound speed in m/s |
| `weber(rho, speed, length, surface_tension)` | ρU²L/σ | Surface tension in N/m |
| `euler(delta_p, rho, speed)` | Δp/(ρU²) | Signed pressure difference in Pa |
| `strouhal(frequency, length, speed)` | fL/U | Frequency in cycles per second |
| `cavitation(pressure, vapor_pressure, rho, speed)` | (p−pᵥ)/(ρU²/2) | Both pressures absolute in Pa. The result can be negative. Cavitation onset requires additional flow information. |
| `reynolds_speed_ratio(length_ratio, viscosity_ratio)` | (νₘ/νₚ)/(Lₘ/Lₚ) | Kinematic viscosity ratio. Matches Re. |
| `froude_speed_ratio(length_ratio, gravity_ratio)` | √[(gₘ/gₚ)(Lₘ/Lₚ)] | Matches Fr. Gravity ratio defaults to 1 in Python. |

All scalar results are dimensionless. Supply positive characteristic lengths, fluid properties, gravity and scale ratios. Speed and frequency are magnitudes. Speed must be positive wherever it occurs in a denominator. For geometrically similar models, each speed ratio enforces one selected criterion. A quarter-scale model with equal gravity and equal kinematic viscosity needs half the prototype speed to match Fr and four times the prototype speed to match Re.

The formula conventions and drag example follow the University of Illinois mechanics reference. The cavitation convention uses dynamic pressure in the denominator as in the Iowa lecture. [Illinois, dimensional analysis and scale models](https://www.mechref.org/fluid/dimensional_analysis/) · [Iowa, dimensional analysis and similitude](https://stern.lab.uiowa.edu/sites/stern.lab.uiowa.edu/files/2026-10/Chapter5-ME5160-2026.pdf)

## Buckingham Pi

For each variable supply a column of base-dimension exponents. Each returned vector **b** satisfies **Db = 0**, so the product of the variables raised to these exponents is dimensionless. The rank determines the number of independent groups, regardless of redundant rows. Variable selection and the physical relation between groups remain with the caller. [Bar-Meir, chapter 9](https://eng.libretexts.org/Bookshelves/Civil_Engineering/Fluid_Mechanics_(Bar-Meir)/09:_Dimensional_Analysis)

```python
from veritas.fluids.similarity import buckingham_pi

# Columns: density, speed, length, dynamic viscosity, drag force
dimensions = [[1, 0, 0, 1, 1], [-3, 1, 1, -1, 1], [0, -1, 0, -1, -2]]
print(buckingham_pi(dimensions))
# {'rank': 3, 'basis': [[-1, -1, -1, 1, 0], [-1, -2, -2, 0, 1]]}
```

The groups are μ/(ρUL) and F/(ρU²L²). The first is the reciprocal of Re. Reordering columns can produce a different valid basis. Both implementations choose pivot columns left to right and return one primitive integer vector for each free column with a positive free exponent. Python uses rational row reduction. JavaScript uses fraction-free elimination with BigInt and returns BigInt exponents. Inputs are small integer matrices with 1–7 rows, 1–32 columns and absolute entries up to 64.

Shared cases in `tests/similarity_cases.json` exercise signed pressures, consistent SI/CGS rescaling, invalid divisors, redundant dimensions, independent columns and fractional pivots. Browser smoke tests exercise the menu, the drag example and an inconsistent variable list.
