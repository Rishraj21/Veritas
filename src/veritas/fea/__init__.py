"""Two-node, small-strain axial bar finite elements in one dimension."""
from math import fsum
from collections.abc import Mapping
from ..math import Tridiagonal
from ..math._validation import finite, positive


def axial_bar(nodes, modulus, area, nodal_forces, prescribed, line_loads=None):
    """Piecewise E,A and axial line loads; displacement constraints map node indices to metres."""
    x = tuple(finite(v, "node coordinate") for v in nodes)
    n = len(x)
    if n < 2 or any(b <= a for a,b in zip(x,x[1:])):
        raise ValueError("Supply at least two strictly increasing node coordinates")
    e = tuple(positive(v, "element modulus") for v in modulus)
    sections = tuple(positive(v, "element area") for v in area)
    force = [finite(v, "nodal force") for v in nodal_forces]
    distributed = [0.]*(n-1) if line_loads is None else [finite(v, "line load") for v in line_loads]
    if len(force) != n or any(len(seq) != n-1 for seq in (e,sections,distributed)):
        raise ValueError("Supply one force per node and one E, area and line load per element")
    if not isinstance(prescribed, Mapping) or not prescribed:
        raise ValueError("At least one prescribed axial displacement is required")
    fixed = {}
    for i, value in prescribed.items():
        if type(i) is not int or not 0 <= i < n:
            raise ValueError("Invalid zero-based displacement constraint")
        fixed[i] = finite(value, "prescribed displacement")
    lengths = [positive(b-a, "element length") for a,b in zip(x,x[1:])]
    stiffness = [positive(mod*sec/l, "element stiffness") for mod,sec,l in zip(e,sections,lengths)]
    diagonal = [0.]*n
    off = [-k for k in stiffness]
    for i,(k,q,l) in enumerate(zip(stiffness,distributed,lengths)):
        diagonal[i] += k
        diagonal[i+1] += k
        force[i] += q*l/2
        force[i+1] += q*l/2
    # Retain the unconstrained loads for reactions. Eliminate known displacements symmetrically.
    rhs = force.copy()
    for i, value in fixed.items():
        if i:
            rhs[i-1] -= off[i-1]*value
            off[i-1] = 0.
        if i+1 < n:
            rhs[i+1] -= off[i]*value
            off[i] = 0.
    for i,value in fixed.items():
        diagonal[i], rhs[i] = 1., value
    u = Tridiagonal(off,diagonal,off).factor().solve(rhs)
    strains = tuple(finite((b-a)/l) for a,b,l in zip(u,u[1:],lengths))
    stresses = tuple(finite(mod*eps) for mod,eps in zip(e,strains))
    axial = tuple(finite(s*a) for s,a in zip(stresses,sections))
    residual = [-f for f in force]
    for i,p in enumerate(axial):
        residual[i] -= p
        residual[i+1] += p
    return {"displacement":u, "strain":strains, "stress":stresses, "axial_force":axial,
            "reactions":{i:finite(residual[i]) for i in fixed},
            "max_free_residual":max((abs(finite(v)) for i,v in enumerate(residual) if i not in fixed), default=0.),
            "strain_energy":finite(fsum(0.5*p*eps*l for p,eps,l in zip(axial,strains,lengths)))}
