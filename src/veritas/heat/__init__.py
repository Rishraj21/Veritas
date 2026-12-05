"""Steady adiabatic-to-ambient two-stream exchangers with constant heat capacities and U."""
from math import expm1, log, log1p

from ..math._validation import finite, positive


def log_mean_difference(delta_t1, delta_t2):
    """Log mean of two positive terminal hot-minus-cold differences in K."""
    a, b = sorted((positive(delta_t1, "first end difference"), positive(delta_t2, "second end difference")))
    if a == b:
        return a
    diff = b-a
    log_ratio = log1p(diff/a) if diff <= a else log(b)-log(a)
    return finite(diff/log_ratio)


def _arrangement(value):
    if value not in ("parallel", "counterflow"):
        raise ValueError("Choose parallel or counterflow")


def exchanger_rating(hot_in, cold_in, hot_capacity, cold_capacity, conductance, arrangement):
    """Capacity rates in W/K, UA in W/K. Returns heat rate to the cold stream and exit temperatures."""
    _arrangement(arrangement)
    th, tc = positive(hot_in,"hot inlet temperature"), positive(cold_in,"cold inlet temperature")
    ch, cc = positive(hot_capacity,"hot capacity rate"), positive(cold_capacity,"cold capacity rate")
    ua = finite(conductance, "UA")
    if th < tc or ua < 0:
        raise ValueError("Use hot inlet ≥ cold inlet and nonnegative conductance")
    cmin, cmax = min(ch,cc), max(ch,cc)
    ntu, cr = finite(ua/cmin), cmin/cmax
    if arrangement == "parallel":
        effectiveness = -expm1(-ntu*(1+cr))/(1+cr)
    else:
        phi = ntu if cr == 1 else -expm1(-ntu*(1-cr))/(1-cr)
        effectiveness = phi/(1+cr*phi)
    q = finite(effectiveness*cmin*(th-tc))
    return {"heat_rate":q, "hot_out":finite(th-q/ch), "cold_out":finite(tc+q/cc),
            "effectiveness":finite(effectiveness), "ntu":ntu}


def exchanger_area(heat_rate, overall_u, hot_in, hot_out, cold_in, cold_out, arrangement):
    """Area in m² from specified duty and terminal temperatures; F=1 for the supported geometries."""
    _arrangement(arrangement)
    th1,th2,tc1,tc2 = (positive(v,"absolute stream temperature") for v in (hot_in,hot_out,cold_in,cold_out))
    q = finite(heat_rate, "heat rate into cold stream")
    u = positive(overall_u,"overall heat transfer coefficient")
    if q < 0 or th2 > th1 or tc2 < tc1:
        raise ValueError("Input duty and terminal temperatures must follow hot-to-cold heat transfer")
    if (q == 0) != (th1 == th2) or (q == 0) != (tc1 == tc2):
        raise ValueError("Duty and stream temperature changes must agree for finite capacity rates")
    differences = (th1-tc1, th2-tc2) if arrangement == "parallel" else (th1-tc2, th2-tc1)
    lm = log_mean_difference(*differences)
    return {"area":finite(q/u/lm), "lmtd":lm}
