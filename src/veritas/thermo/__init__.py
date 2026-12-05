"""Calorically perfect gas models. Absolute SI temperatures and pressures."""
from math import exp, expm1, log

from ..math._validation import finite, positive


def _properties(cp, gas_constant):
    cp = positive(cp, "specific heat at constant pressure")
    r = positive(gas_constant, "specific gas constant")
    if cp <= r:
        raise ValueError("cp must exceed the gas constant so that cv is positive")
    return cp, r


def polytropic(inlet_pressure, inlet_temperature, volume_ratio, exponent, cp, gas_constant):
    """Quasistatic p*v**n=constant, fixed mass, boundary work only. Returns specific energies."""
    p1 = positive(inlet_pressure, "absolute inlet pressure")
    t1 = positive(inlet_temperature, "inlet temperature")
    log_v = log(positive(volume_ratio, "final / initial volume"))
    n = finite(exponent, "polytropic exponent")
    cp, r = _properties(cp, gas_constant)
    cv = cp-r
    log_t = (1-n)*log_v
    change = expm1(log_t)
    work = r*t1*(log_v if n == 1 else change/(1-n))
    du = cv*t1*change
    return {"pressure":positive(p1*exp(-n*log_v), "final pressure"),
            "temperature":positive(t1*exp(log_t), "final temperature"),
            "work_out":finite(work), "internal_energy_change":finite(du), "heat_in":finite(du+work),
            "entropy_change":finite((cv*(1-n)+r)*log_v)}


def brayton(inlet_temperature, turbine_inlet_temperature, pressure_ratio, cp, gas_constant,
            compressor_efficiency=1.0, turbine_efficiency=1.0):
    """Simple air-standard Brayton heat engine, constant cp, adiabatic turbomachines."""
    t1 = positive(inlet_temperature, "compressor inlet temperature")
    t3 = positive(turbine_inlet_temperature, "turbine inlet temperature")
    ratio = positive(pressure_ratio, "compressor outlet / inlet pressure")
    cp, r = _properties(cp, gas_constant)
    ec = positive(compressor_efficiency, "compressor efficiency")
    et = positive(turbine_efficiency, "turbine efficiency")
    if ratio <= 1 or ec > 1 or et > 1:
        raise ValueError("Use compression ratio > 1 and efficiencies in (0,1]")
    log_t = r/cp*log(ratio)
    rise, drop = t1*expm1(log_t)/ec, -et*t3*expm1(-log_t)
    t2, t4 = t1+rise, t3-drop
    heat_in = cp*(t3-t2)
    net = cp*(drop-rise)
    if heat_in <= 0 or net <= 0:
        raise ValueError("Inputs must give positive heat addition and positive net shaft work")
    return {"compressor_exit":finite(t2), "turbine_exit":finite(t4), "compressor_work":finite(cp*rise),
            "turbine_work":finite(cp*drop), "net_work":finite(net), "heat_in":finite(heat_in),
            "heat_rejected":finite(cp*(t4-t1)), "efficiency":finite(net/heat_in)}
