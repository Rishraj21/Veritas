"""Conservative one-dimensional scalar transport on uniform finite volumes."""
from math import fsum
from ..math import Tridiagonal
from ..math._validation import finite, positive


def steady_transport(length, velocity, diffusivity, left_value, right_value, cell_sources, *, scheme="upwind"):
    """Solve d(u φ − D φ')/dx = S on cell centers; S is one cell-average per cell."""
    length = positive(length, "domain length")
    u, d = finite(velocity, "velocity"), positive(diffusivity, "diffusivity")
    left, right = finite(left_value, "left boundary"), finite(right_value, "right boundary")
    source = [finite(s, "cell source") for s in cell_sources]
    if not source or scheme not in ("upwind", "central"):
        raise ValueError("Supply at least one cell source and an upwind or central scheme")
    n = len(source)
    dx = positive(length/n, "cell width")
    diffusion = positive(d/dx, "face diffusion coefficient")
    pe = finite(u/diffusion, "cell Peclet number")
    # Every face flux has the form A*phi_west − B*phi_east.
    if scheme == "central":
        if abs(pe) > 2:
            raise ValueError("Central scheme requires |cell Peclet| ≤ 2 for bounded coefficients")
        a, b = diffusion+u/2, diffusion-u/2
        west = (2*diffusion+u, 2*diffusion)
        east = (2*diffusion, 2*diffusion-u)
    else:
        forward, backward = max(u,0), max(-u,0)
        a, b = diffusion+forward, diffusion+backward
        west = east = (2*diffusion+forward, 2*diffusion+backward)
    diagonal = [a+b]*n
    diagonal[0] += west[1]-b
    diagonal[-1] += east[0]-a
    production = [finite(s*dx) for s in source]
    rhs = production.copy()
    rhs[0] += west[0]*left
    rhs[-1] += east[1]*right
    system = Tridiagonal([-a]*(n-1), diagonal, [-b]*(n-1))
    values = system.factor().solve(rhs)
    flux = [finite(west[0]*left-west[1]*values[0])]
    flux.extend(finite(a*v1-b*v2) for v1,v2 in zip(values,values[1:]))
    flux.append(finite(east[0]*values[-1]-east[1]*right))
    return {"centers": tuple((i+0.5)*dx for i in range(n)), "values": values, "face_flux": tuple(flux),
            "cell_peclet": pe, "max_cell_imbalance": max(abs(fsum([f2,-f1,-s])) for f1,f2,s in zip(flux,flux[1:],production)),
            "global_imbalance": finite(fsum([flux[-1], -flux[0], -fsum(production)]))}
