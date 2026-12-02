"""One-dimensional calorically perfect gas in SI. Ratios use absolute pressures."""
from math import exp, log, log1p, sqrt

from ..math import bisection
from ..math._validation import finite, positive
from . import _nonnegative


def _gamma(value):
    value = finite(value, "specific heat ratio")
    if value <= 1:
        raise ValueError("Specific heat ratio must exceed one")
    return value


def isentropic(mach, gamma=1.4):
    """Static-to-stagnation ratios at a prescribed local Mach number."""
    m = _nonnegative(mach, "Mach number")
    g = _gamma(gamma)
    log_t = -log1p((g - 1) * m*m / 2)
    return {"temperature_ratio": exp(log_t), "pressure_ratio": exp(g * log_t / (g - 1)),
            "density_ratio": exp(log_t / (g - 1))}


def _log_area(m, g):
    # log1p keeps the base ratio close to unity accurate near the throat.
    return -log(m) + (g + 1) / (2 * (g - 1)) * log1p((g - 1) / (g + 1) * (m - 1) * (m + 1))


def area_ratio(mach, gamma=1.4):
    return finite(exp(_log_area(positive(mach, "Mach number"), _gamma(gamma))))


def area_mach(area, branch, gamma=1.4):
    """Return branch-specific Mach and absolute log-area residual, 1e-8 ≤ M ≤ 50."""
    area = positive(area, "A/A*")
    g = _gamma(gamma)
    if area < 1 or branch not in ("subsonic", "supersonic"):
        raise ValueError("Supply A/A* ≥ 1 and subsonic or supersonic branch")
    if area == 1:
        return {"mach": 1.0, "log_residual": 0.0, "iterations": 0}
    bounds = (log(1e-8), 0) if branch == "subsonic" else (0, log(50))
    target = log(area)
    result = bisection(lambda x: _log_area(exp(x), g) - target, *bounds, xtol=1e-13, ftol=1e-11)
    if not result.converged:
        raise ValueError("Area/Mach solution did not converge")
    return {"mach": exp(result.root), "log_residual": result.residual, "iterations": result.iterations}


def choked_flux(total_pressure, total_temperature, gas_constant, gamma=1.4):
    g = _gamma(gamma)
    pressure = positive(total_pressure, "absolute stagnation pressure")
    temperature = positive(total_temperature, "stagnation temperature")
    r = positive(gas_constant, "specific gas constant")
    factor = exp(-(g + 1) / (2 * (g - 1)) * log1p((g - 1) / 2))
    return finite(pressure * sqrt(g / r / temperature) * factor)


def normal_shock(mach, gamma=1.4):
    """Upstream M>1, downstream-to-upstream ratios in a stationary adiabatic shock."""
    m = positive(mach, "upstream Mach number")
    if m <= 1:
        raise ValueError("Normal shock requires supersonic upstream flow")
    g = _gamma(gamma)
    m2 = m*m
    pressure = 1 + 2 * g / (g + 1) * (m - 1) * (m + 1)
    density = (g + 1) / ((g - 1) + 2 / m2)
    downstream = sqrt((1 + (g - 1) * m2 / 2) / (g*m2 - (g - 1)/2))
    recovery = exp((g * log(density) - log(pressure)) / (g - 1))
    return {"downstream_mach": finite(downstream), "pressure_ratio": finite(pressure),
            "density_ratio": finite(density), "temperature_ratio": finite(pressure / density),
            "total_pressure_ratio": finite(recovery)}
