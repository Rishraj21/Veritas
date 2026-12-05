# Ideal gases and heat exchangers

**Thermal calculations** on the laboratory home page includes six forms. Pressures are absolute Pa, temperatures are K, specific energies are J/kg, and stream heat rates are W. The browser and Python package use the same units.

## Engineering thermodynamics

`veritas.thermo.polytropic(p1, T1, volume_ratio, exponent, cp, gas_constant)` models a closed, fixed-mass ideal gas undergoing quasistatic boundary work with constant specific heats. For volume ratio v₂/v₁ = r and exponent n, p₂/p₁ = r⁻ⁿ and T₂/T₁ = r¹⁻ⁿ. Work out is positive. At n = 1 it is R T₁ ln r. The nearby cases use an exponential-minus-one evaluation to retain precision near isothermal conditions. Heat in equals the internal-energy change plus boundary work. Entropy change uses constant cv = cp−R. [Yan, *Introduction to Engineering Thermodynamics*, boundary work](https://eng.libretexts.org/Bookshelves/Mechanical_Engineering/Introduction_to_Engineering_Thermodynamics_(Yan)/04%3A_The_First_Law_of_Thermodynamics_for_Closed_Systems/4.04%3A_Work)

`veritas.thermo.brayton(T1, T3, pressure_ratio, cp, gas_constant, compressor_efficiency, turbine_efficiency)` evaluates a simple air-standard Brayton cycle. Supply inlet temperatures and positive isentropic efficiencies up to unity. Compressor and turbine traverse the same pressure ratio. Heat addition and rejection take place at constant pressure. The model requires positive net shaft work and heat addition. Output includes both exit temperatures, component works, heat transfers and cycle efficiency. It omits pressure loss, variable specific heats and fuel chemistry. [NASA, engine thermodynamics and station relations](https://www.grc.nasa.gov/www/k-12/airplane/EngineTheory.pdf)

## Heat exchanger rating and sizing

`veritas.heat.exchanger_rating(Th_in, Tc_in, Ch, Cc, UA, arrangement)` predicts both outlets from inlet conditions and conductance. Capacity rates C = ṁcp are in W/K. The effectiveness–NTU relations use finite positive capacity rates, constant U, steady sensible heat transfer, and negligible exchange with the surroundings. For counterflow and equal capacity rates the exact limiting result is ε = NTU/(1+NTU). For parallel flow ε = [1−exp(−NTU(1+Cr))]/(1+Cr), where Cr = Cmin/Cmax. Both arrangements allow zero conductance.

`veritas.heat.exchanger_area(Q, U, Th_in, Th_out, Tc_in, Tc_out, arrangement)` evaluates A = Q/(U ΔTlm). The arrangement is `"parallel"` or `"counterflow"`. Enter the two streams in their own flow directions. Counterflow pairs hot inlet with cold outlet. The function requires positive terminal differences and temperature changes consistent with the supplied duty. Equal terminal differences use their common value. The ideal geometries use correction factor 1. [MIT, heat exchanger analysis](https://web.mit.edu/10.302/www/Fall2000/F99SOL.pdf)

```python
from veritas.heat import exchanger_rating, exchanger_area
rated = exchanger_rating(400, 300, 1000, 1000, 1000, "counterflow")
assert rated["hot_out"] == rated["cold_out"] == 350
size = exchanger_area(rated["heat_rate"], 500, 400, 350, 300, 350, "counterflow")
assert size["area"] == 2
```

Tests compare boundary work with independent pressure–volume quadrature, verify the ideal Brayton efficiency and check energy conservation with component losses. Exchanger tests recover a specified UA from both independently computed outlet temperatures over unequal, equal and nearly equal capacity rates. Broader phase 4/5 work includes real-fluid and mixture properties, exergy, refrigeration cycles, convection correlations, radiation and species transport.
