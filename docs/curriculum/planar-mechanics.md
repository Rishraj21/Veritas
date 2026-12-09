# Planar mechanics and strength of materials

Open **Planar truss analysis** or **Simply supported beam** from the numerical laboratory. Both tools run locally in the browser. The Python package exposes their equations and additional section, contact and stress calculations. Inputs use SI units.

## Equilibrium and motion

| Python function in `veritas.mechanics` | Inputs, outputs and limits |
|---|---|
| `resultant` | Point forces (x, y, Fx, Fy), free couples and an origin. Returns ΣF in N and Σ[(x−xo)Fy−(y−yo)Fx]+ΣC in N·m. Counterclockwise moments are positive. |
| `pin_roller` | One pin, one directional roller and applied loads. Solves moment balance about the pin followed by force balance. A negative signed roller reaction requires restraint against separation. Rejects a roller with negligible moment arm. |
| `truss` | Planar frictionless pins, straight two-force members and applied loads at joints. Each directed support reaction contributes one unknown. Assembles both force equations at every joint and solves by scaled partial pivoting. Tensile member forces are positive. Returns ordered member forces, scalar support reactions, largest component of joint imbalance in N and dimensionless backward error. |
| `composite_rectangles` | Axis-aligned rectangles described by (center x, center y, width, height, sign). Returns net area, centroid, centroidal Ix, Iy and positive-convention Ixy = ∫xy dA. Supply nonoverlapping material rectangles and holes contained in the material. The function integrates the supplied signed regions and checks basic moment consistency. |
| `static_contact` | Required tangential reaction, friction limit μN and remaining margin for known compression N. At equality the contact is at impending slip. |
| `particle_motion` | Constant acceleration in two dimensions. Returns final position and velocity, impulse mΔv, and work m a·Δx. |

The truss solver accepts 2–64 distinct joints. Member and reaction counts must satisfy m+r = 2j. The equations still have to be independent. Singular geometries and mechanisms are rejected. The dense matrix costs O(j²) storage and O(j³) arithmetic. A small residual verifies equilibrium for the supplied idealization. Member stiffness, joint displacement, buckling and connections require additional models. [Engineering Statics, method of joints](https://engineeringstatics.org/method-of-joints.html) · [Parallel-axis theorem](https://engineeringstatics.org/parallel-axis-theorem-section.html)

## Strength of materials

| Python function in `veritas.solids` | Inputs, outputs and limits |
|---|---|
| `simply_supported_beam` | Constant E and I, point loads in N and uniform load segments in N/m. Downward applied loads are positive. At each requested position, returns right-hand shear, sagging moment, slope and upward deflection. The right support reaction is included at x=L. |
| `plane_stress` | σx, σy, τxy in Pa and counterclockwise axes rotation in radians. Returns rotated components, in-plane principal stresses, maximum in-plane shear and plane-stress von Mises equivalent. Out-of-plane principal stress is zero. |
| `bending_stress` | σ = −My/I for distance measured upward from the neutral axis. |
| `euler_buckling` | Ideal elastic critical load π²EI/(KL)². The caller supplies the effective-length factor and the second moment about the buckling axis. |

For the beam, first take moments to find the reactions, then integrate shear and moment across each loaded interval. The integration constants impose zero displacement at both supports. The resulting slope and deflection are continuous through a point load. The shear jumps by the signed point force. In a slender beam with a midspan downward load P, the center moment is PL/4 and the upward-positive deflection is −PL³/(48EI). Shear deformation, variable stiffness, support settlement and geometric nonlinearity are outside this implementation. [Illinois Mechanics Reference, stress transformation](https://www.mechref.org/sol/stress_transformation/) · [Engineering Library, beam formulas](https://engineeringlibrary.org/reference/beam-analysis-air-force-stress-manual)

```python
from veritas.mechanics import truss
from veritas.solids import simply_supported_beam

frame = truss([(0, 0), (4, 0), (2, 3)], [(0, 1), (0, 2), (1, 2)],
              [(0, 1, 0), (0, 0, 1), (1, 0, 1)], [(0, 0), (0, 0), (0, -1200)])
print(frame["member_forces"][0])  # 400 N tension

beam = simply_supported_beam(4, 200e9, 1e-5, [(2, 1000)], [], [0, 2, 4])
print(beam["stations"][1]["deflection"])  # about -0.000667 m
```

Tests check truss equilibrium, rigid rotation, reversed member orientation, mechanisms, translated composite sections, work–energy consistency and stress invariants. Beam tests cover full-span uniform loading, individual point loads, distributed loads on partial spans and superposition. An independent local comparison used ten Hermite beam elements on a 5 m span with EI = 800,000 N·m². Across 80 synthetic mixed-load cases, the largest absolute difference at the nodes was 5.82×10⁻¹⁷ m (rounded upward). These are mathematical verification cases.

This is partial coverage of phases 2 and 3. Remaining topics include three-dimensional equilibrium, general rigid-body dynamics, indeterminate structures, shear flow and broader failure models.
