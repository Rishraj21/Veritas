"""Fully developed Newtonian internal flow, Darcy losses and fixed-resistance systems."""
from math import fsum, log10, pi, sqrt

from . import _nonnegative
from ..math import bisection
from ..math._validation import finite, positive


def pipe_flow(pressure_drop, radius, viscosity, length):
    """Signed volumetric rate in a no-slip circular pipe, m³/s."""
    gradient = finite(pressure_drop) / positive(length, "length")
    radius = positive(radius, "radius")
    return finite(pi / 8 * gradient / positive(viscosity, "viscosity") * radius**4)


def _coordinate(value, limit):
    value = _nonnegative(value, "coordinate")
    if value > positive(limit, "wall distance"):
        raise ValueError("Coordinate lies outside the fluid")
    return value


def couette_flow(wall_speed, gap, y):
    return finite(finite(wall_speed) * (_coordinate(y, gap) / gap))


def plane_poiseuille(pressure_gradient, gap, viscosity, y):
    y = _coordinate(y, gap)
    return finite(finite(pressure_gradient) / positive(viscosity, "viscosity") * y * (gap - y) / 2)


def pipe_profile(pressure_drop, radius, viscosity, length, r):
    """Point and mean speed, flow rate and signed fluid shear stress at the wall."""
    r = _coordinate(r, radius)
    flow = pipe_flow(pressure_drop, radius, viscosity, length)
    mean = flow / (pi * radius**2)
    return {"velocity": finite(2 * mean * (1 - r/radius) * (1 + r/radius)),
            "mean": finite(mean), "flow": flow, "wall_stress": finite(-pressure_drop * radius / (2 * length))}


def darcy_factor(reynolds, relative_roughness=0):
    """Darcy factor and residual in the Colebrook variable x=1/sqrt(f)."""
    re = positive(reynolds, "Reynolds number")
    rough = _nonnegative(relative_roughness, "relative roughness")
    if rough > 0.05:
        raise ValueError("Use relative roughness at most 0.05")
    if re < 2300:
        return {"darcy": finite(64/re), "residual": 0.0, "iterations": 0}
    if re < 4000 or re > 1e8:
        raise ValueError("Turbulent Colebrook model requires 4000 ≤ Re ≤ 1e8")

    def residual(x):
        return x + 2 * log10(rough / 3.7 + 2.51 * x / re)

    result = bisection(residual, 1, 32, xtol=1e-12, ftol=2e-12)
    if not result.converged:
        raise ValueError("Colebrook iteration did not converge")
    return {"darcy": 1 / result.root**2, "residual": result.residual, "iterations": result.iterations}


def pipe_losses(speed, length, diameter, darcy, minor_k=0, gravity=9.80665):
    """Head-loss magnitudes, m. Darcy factor is four times Fanning."""
    velocity_head = _nonnegative(speed, "speed")**2 / (2 * positive(gravity, "gravity"))
    major = _nonnegative(darcy, "Darcy factor") * _nonnegative(length, "length") / positive(diameter, "diameter") * velocity_head
    minor = _nonnegative(minor_k, "loss coefficient") * velocity_head
    return {"major": finite(major), "minor": finite(minor), "total": finite(major + minor)}


def quadratic_pipes(flow, resistances, *, parallel=False):
    """Fixed coefficients h=R Q|Q| in SI; identical terminal heads in parallel."""
    flow = finite(flow)
    values = [positive(r, "head-loss resistance") for r in resistances]
    if not values or not isinstance(parallel, bool):
        raise ValueError("Supply pipe resistances and a boolean parallel flag")
    if parallel:
        weights = [1 / sqrt(r) for r in values]
        total = fsum(weights)
        flows = [finite(flow * (w / total)) for w in weights]
        resistance = (1 / total)**2
    else:
        flows = [flow] * len(values)
        resistance = fsum(values)
    return {"resistance": finite(resistance), "head_difference": finite(resistance * flow * abs(flow)),
            "flows": flows}


def hydraulic_diameter(area, wetted_perimeter):
    return finite(4 * positive(area, "flow area") / positive(wetted_perimeter, "wetted perimeter"))


def laminar_pressure_drop(flow, radius, viscosity, length):
    """Inlet minus outlet pressure in Pa for a prescribed signed circular-pipe flow."""
    resistance_inverse = pipe_flow(1, radius, viscosity, length)
    if resistance_inverse == 0:
        raise ValueError("Pipe conductance is below floating-point range")
    return finite(finite(flow) / resistance_inverse)
