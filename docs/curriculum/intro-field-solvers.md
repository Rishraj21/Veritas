# Introductory finite-volume and finite-element solvers

Open **One-dimensional field solvers** from the numerical laboratory. The transport example plots the finite-volume field and the analytical solution at cell centers. The bar example compares numerical and analytical nodal displacements and reports the support reaction. Both browser examples support 2–4096 cells or elements. Each solver uses three diagonals, with O(N) work and storage.

## Steady scalar transport

`veritas.cfd.steady_transport(length, velocity, diffusivity, left_value, right_value, cell_sources, scheme="upwind")` solves dF/dx = S where F = uφ − D dφ/dx. Input positive length in m and D in m²/s, signed constant velocity in m/s, fixed endpoint values, and one source averaged over each cell (scalar units/s). The number of sources determines the grid size. The browser uses φ(0) = 0, φ(L) = 1 and zero source.

Each control volume uses the same numerical face flux as its neighbor, making interior fluxes cancel in the global balance. Interior diffusion uses the center-to-center distance. End-face diffusion uses half a cell width. For central differencing, the boundary advective value is the prescribed endpoint and the interior face uses the mean. Upwinding uses the donor on each face, including inflow and outflow boundaries. Central differencing is restricted to |u Δx/D| ≤ 2. Upwinding adds numerical diffusion at coarse resolution.

Outputs include all cell-center values, N+1 positive-x face fluxes, cell Peclet number, maximum absolute local imbalance and signed global imbalance. The physical residual is an integrated flux imbalance in scalar units × m/s. The mathematical benchmark with zero source uses φ(x) = [exp(ux/D)−1]/[exp(uL/D)−1]. [NPTEL, transport discretization and cell Peclet number](https://archive.nptel.ac.in/content/storage2/courses/112108091/module4/lecture4.pdf)

| Scheme at u = 3 m/s, D = 1 m²/s and L = 1 m | 40-cell max error | 80-cell max error | 160-cell max error | Last refinement order |
|---|---:|---:|---:|---:|
| Upwind | 0.0101018 | 0.00521664 | 0.00265200 | 0.976 |
| Central | 0.000727894 | 0.000183477 | 0.0000460582 | 1.994 |

All six discrete solves had maximum local imbalance below 3×10⁻¹⁴ in the normalized example. Refinement is still needed to assess discretization error.

## Axial elasticity

`veritas.fea.axial_bar(nodes, modulus, area, nodal_forces, prescribed, line_loads=None)` assembles a continuous chain of two-node bar elements under small axial strain. Nodes (m) must increase. Each element has constant E (Pa), section area (m²) and optional axial line load (N/m). Nodal forces are in N. Supply at least one fixed displacement using a dictionary from zero-based node index to metres. Nonzero support settlements and multiple prescribed displacements are supported.

Each stiffness matrix is EA/ℓ times [[1,−1],[−1,1]]. A constant distributed load contributes qℓ/2 to each endpoint. Known displacements are eliminated before the band solve. Tension-positive element strain is (u₂−u₁)/ℓ. The solver recovers support reactions as internal minus applied nodal force, including loads applied directly at supports. Outputs include displacement, strain, stress, member force, reactions, largest free-node equilibrium residual and elastic strain energy in J. The browser uses a uniform fixed-free bar with a line load and tip force. [University of Alberta, one-dimensional linear elements](https://engcourses-uofa.ca/books/introduction-to-solid-mechanics/finite-element-analysis/fea-in-one-dimension/one-dimensional-linear-elements/)

Tests cover a constant-strain patch on a nonuniform grid, stepped stiffness, prescribed settlement, all-constrained nodes, distributed loading and first-order element stress convergence. Independent dense NumPy assembly on 100 heterogeneous bars agreed with the band solution to 2.38×10⁻¹⁷ m in nodal displacement. For a uniform bar with constant line load, the linear elements recover exact nodal displacements while strain remains piecewise constant.

```python
from veritas.cfd import steady_transport
from veritas.fea import axial_bar

flow = steady_transport(1, 3, 1, 0, 1, [0]*80, scheme="central")
print(flow["max_cell_imbalance"])
bar = axial_bar([0, 1, 3], [200, 100], [2, 1], [0, 0, 20], {0: 0.1})
print(bar["displacement"])  # approximately (0.1, 0.15, 0.55) m
```

These are initial phase 6 and 7 models. Multidimensional CFD, pressure–velocity coupling, multidimensional elements, contact, nonlinear constitutive behavior and external-solver comparisons remain open.
