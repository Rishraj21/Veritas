"""SI models for measurement, external flows, hydraulic machines and open channels."""
from math import hypot, pi, sqrt
from ..math import bisection
from ..math._validation import finite, positive
from . import _nonnegative


def pitot_speed(delta_p, density):
    return finite(sqrt(2 * _nonnegative(delta_p, "stagnation minus static pressure") / positive(density, "density")))


def differential_meter(delta_p, density, upstream_diameter, throat_diameter, discharge_coefficient):
    """Equal-elevation taps, incompressible flow. Calibration supplied by the caller."""
    diameter = positive(upstream_diameter, "upstream diameter")
    throat = positive(throat_diameter, "throat diameter")
    if throat >= diameter:
        raise ValueError("Throat must be smaller than upstream diameter")
    beta = throat / diameter
    correction = sqrt(((diameter - throat) / diameter) * (1 + beta) * (1 + beta * beta))
    return finite(positive(discharge_coefficient, "discharge coefficient") * pi * throat**2 / 4
                  * pitot_speed(delta_p, density) / correction)


def force_from_coefficient(density, speed, area, coefficient):
    """Signed force along the axis defining the supplied coefficient."""
    return finite(positive(density, "density") * _nonnegative(speed, "speed")**2
                  * positive(area, "reference area") * finite(coefficient) / 2)


def stokes_settling(particle_density, fluid_density, diameter, viscosity, gravity=9.80665):
    """Isolated rigid sphere. Positive terminal speed means settling downward."""
    rho = positive(fluid_density, "fluid density")
    difference = positive(particle_density, "particle density") - rho
    d = positive(diameter, "diameter")
    mu = positive(viscosity, "viscosity")
    speed = finite(difference * positive(gravity, "gravity") * d*d / (18 * mu))
    re = finite(rho * abs(speed) * d / mu)
    if re > 0.1:
        raise ValueError("Predicted particle Reynolds number exceeds the model limit of 0.1")
    return {"speed": speed, "reynolds": re}


def blasius_plate(speed, distance, kinematic_viscosity):
    """Smooth laminar flat plate in uniform flow with zero pressure gradient."""
    x = positive(distance, "distance")
    re = finite(positive(speed, "speed") * x / positive(kinematic_viscosity, "kinematic viscosity"))
    if not 1e4 <= re <= 5e5:
        raise ValueError("Use this thin laminar layer model at 1e4 ≤ Re_x ≤ 5e5")
    root = sqrt(re)
    return {"reynolds": re, "cf_local": 0.664 / root, "cf_average": 1.328 / root,
            "displacement_thickness": finite(1.7208 * x / root),
            "momentum_thickness": finite(0.6641 * x / root)}


def machine_power(density, discharge, head, efficiency, gravity=9.80665):
    """Pump input and turbine output for the same hydraulic power magnitude."""
    eta = positive(efficiency, "efficiency")
    if eta > 1:
        raise ValueError("Efficiency must be at most one")
    hydraulic = finite(positive(density, "density") * positive(gravity, "gravity")
                       * _nonnegative(discharge, "discharge") * _nonnegative(head, "head"))
    return {"hydraulic": hydraulic, "pump_input": finite(hydraulic / eta), "turbine_output": finite(hydraulic * eta)}


def affinity_ratio(speed_ratio):
    ratio = positive(speed_ratio, "shaft speed ratio")
    return {"flow_ratio": ratio, "head_ratio": finite(ratio**2), "power_ratio": finite(ratio**3)}


def euler_work(inlet_speed, inlet_swirl, outlet_speed, outlet_swirl):
    """Specific work into the fluid in J/kg, swirl signed along rotation."""
    return finite(_nonnegative(outlet_speed, "outlet blade speed") * finite(outlet_swirl)
                  - _nonnegative(inlet_speed, "inlet blade speed") * finite(inlet_swirl))


def operating_point(shutoff_head, pump_coefficient, static_head, system_coefficient):
    """Intersection of decreasing pump and increasing system quadratic characteristics."""
    available = _nonnegative(shutoff_head, "shutoff head") - finite(static_head)
    pump_k = _nonnegative(pump_coefficient, "pump coefficient")
    system_k = _nonnegative(system_coefficient, "system coefficient")
    if available < 0 or pump_k + system_k == 0:
        raise ValueError("No unique forward-flow operating point")
    flow = sqrt(available / (pump_k + system_k))
    return {"discharge": finite(flow), "head": finite(static_head + system_k * flow**2)}


def manning_flow(width, depth, slope, roughness):
    """SI uniform flow in a straight prismatic rectangular channel."""
    width = positive(width, "bottom width")
    depth = _nonnegative(depth, "flow depth")
    radius = width * depth / (width + 2 * depth)
    return finite(width * depth * radius**(2/3) * sqrt(_nonnegative(slope, "energy slope"))
                  / positive(roughness, "Manning n"))


def normal_depth(discharge, width, slope, roughness, max_depth):
    """Bounded inversion. Residual is normalized by requested discharge."""
    q = positive(discharge, "discharge")
    positive(slope, "energy slope")
    limit = positive(max_depth, "depth search limit")
    result = bisection(lambda y: manning_flow(width, y, slope, roughness)/q - 1, 0, limit,
                       xtol=1e-12 * limit, ftol=1e-11)
    if not result.converged:
        raise ValueError("Normal depth did not converge")
    return {"depth": result.root, "relative_residual": result.residual, "iterations": result.iterations}


def rectangular_channel(unit_discharge, depth, gravity=9.80665):
    q = _nonnegative(unit_discharge, "discharge per width")
    y = positive(depth, "upstream depth")
    g = positive(gravity, "gravity")
    speed = q / y
    fr = finite(speed / sqrt(g*y))
    return {"froude": fr, "specific_energy": finite(y + speed**2 / (2*g)),
            "critical_depth": finite((q**2 / g)**(1/3))}


def jump_depth(unit_discharge, depth, gravity=9.80665):
    fr = rectangular_channel(unit_discharge, depth, gravity)["froude"]
    if fr <= 1:
        raise ValueError("Upstream flow must be supercritical")
    return finite(depth * (hypot(1, sqrt(8) * fr) - 1) / 2)


def rectangular_weir(width, head, discharge_coefficient, gravity=9.80665):
    """Free overfall, aerated nappe, negligible approach velocity, sharp rectangular crest."""
    return finite((2/3) * positive(discharge_coefficient, "discharge coefficient")
                  * positive(width, "effective crest width") * sqrt(2*positive(gravity, "gravity"))
                  * _nonnegative(head, "upstream head above crest")**1.5)


def suction_head(suction_pressure, vapor_pressure, density, speed, gravity=9.80665):
    """NPSH available at the suction datum using local static absolute pressure in Pa."""
    difference = _nonnegative(suction_pressure, "absolute suction pressure") - _nonnegative(vapor_pressure, "vapor pressure")
    g = positive(gravity, "gravity")
    return finite((difference / positive(density, "density") + _nonnegative(speed, "speed")**2 / 2) / g)


def gradually_varied_slope(discharge, width, depth, bed_slope, roughness, gravity=9.80665):
    """dy/dx for a prismatic rectangular channel, x downstream, positive falling bed slope."""
    q = _nonnegative(discharge, "discharge")
    k = manning_flow(width, positive(depth, "depth"), 1, roughness)
    fr = rectangular_channel(q / width, depth, gravity)["froude"]
    denominator = (1 - fr) * (1 + fr)
    if abs(denominator) < 1e-8:
        raise ValueError("Gradually varied slope is ill-conditioned near critical flow")
    return finite((finite(bed_slope) - (q/k)**2) / denominator)


def pump_curve_intersections(pump_flows, pump_heads, system_flows, system_heads):
    """All intersections of piecewise-linear head curves inside their common domain.

    Each pair represents an inclusive flow interval; an isolated point has equal
    endpoints. Touching root intervals are combined.
    """
    from ..math import LinearInterpolator
    pump = LinearInterpolator(pump_flows, pump_heads)
    system = LinearInterpolator(system_flows, system_heads)
    if min(pump.xs[0], system.xs[0]) < 0:
        raise ValueError("Discharge nodes must be nonnegative")
    left, right = max(pump.xs[0], system.xs[0]), min(pump.xs[-1], system.xs[-1])
    if right < left:
        return []
    nodes = sorted({x for x in (*pump.xs,*system.xs) if left <= x <= right})
    intervals = []
    previous_x = nodes[0]
    previous_d = finite(pump(previous_x) - system(previous_x))
    if previous_d == 0:
        intervals.append((previous_x, previous_x))
    for x in nodes[1:]:
        difference = finite(pump(x) - system(x))
        if difference == 0:
            if previous_d == 0:
                intervals[-1] = (intervals[-1][0], x)
            else:
                intervals.append((x, x))
        elif previous_d != 0 and ((difference < 0) != (previous_d < 0)):
            scale = max(abs(previous_d), abs(difference))
            a, b = abs(previous_d)/scale, abs(difference)/scale
            root = previous_x + (x-previous_x) * (a/(a+b))
            intervals.append((root, root))
        previous_x, previous_d = x, difference
    return intervals
