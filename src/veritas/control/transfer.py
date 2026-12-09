"""Continuous-time SISO transfer functions through second order.

Polynomial coefficients are supplied in descending powers of s. The
denominator is normalized to monic form. The supported model is proper,
real-coefficient and has dynamic order one or two.
"""
from dataclasses import dataclass
from cmath import phase
from math import ceil, copysign, exp, isfinite, log, pi, sin, cos, sqrt
from ..math._validation import finite, positive, count


@dataclass(frozen=True)
class TransferFunction:
    numerator: tuple
    denominator: tuple
    order: int
    A: tuple
    B: tuple
    C: tuple
    D: float


@dataclass(frozen=True)
class FrequencyResponse:
    omega_rad_s: float
    real: float
    imag: float
    magnitude: float
    phase_rad: float


@dataclass(frozen=True)
class ResponseResult:
    time: tuple
    output: tuple
    kind: str
    step_size: float
    impulse_weight: float


def _coefficients(values, name):
    if isinstance(values, (str, bytes)):
        raise ValueError(f"{name} must be a nonempty sequence of real coefficients")
    try:
        result = tuple(finite(value, f"{name} coefficient") for value in values)
    except TypeError as exc:
        raise ValueError(f"{name} must be a nonempty sequence of real coefficients") from exc
    if not result:
        raise ValueError(f"{name} must not be empty")
    first = 0
    while first < len(result) - 1 and result[first] == 0:
        first += 1
    return result[first:]


def _poly_roots(coefficients):
    degree = len(coefficients) - 1
    if degree == 0:
        return ()
    if degree == 1:
        return (complex(-coefficients[1] / coefficients[0], 0.0),)
    if degree != 2:
        raise ValueError("Only first- and second-order polynomial roots are supported")
    a, b, c = coefficients
    scale = max(abs(a), abs(b), abs(c))
    a, b, c = a / scale, b / scale, c / scale
    discriminant = b * b - 4.0 * a * c
    if discriminant < 0:
        imaginary = sqrt(-discriminant) / (2.0 * a)
        real = -b / (2.0 * a)
        return (complex(real, imaginary), complex(real, -imaginary))
    root = sqrt(discriminant)
    q = -0.5 * (b + copysign(root, b))
    if q == 0:
        value = -b / (2.0 * a)
        return (complex(value, 0.0), complex(value, 0.0))
    return (complex(q / a, 0.0), complex(c / q, 0.0))


def transfer_function(numerator, denominator):
    """Create a proper SISO transfer function with denominator order 1 or 2.

    Example: transfer_function([25], [1, 4, 25]) represents
    25 / (s**2 + 4*s + 25). Coefficients are in descending powers.
    """
    num = _coefficients(numerator, "numerator")
    den = _coefficients(denominator, "denominator")
    if len(den) not in (2, 3):
        raise ValueError("denominator must describe a first- or second-order system")
    if len(num) > len(den):
        raise ValueError("transfer function must be proper (numerator order <= denominator order)")
    if all(value == 0 for value in num):
        raise ValueError("numerator must not be identically zero")
    leading = den[0]
    den = tuple(finite(value / leading, "normalized denominator coefficient") for value in den)
    num = tuple(finite(value / leading, "normalized numerator coefficient") for value in num)
    order = len(den) - 1
    padded = (0.0,) * (order + 1 - len(num)) + num
    direct = padded[0]
    if order == 1:
        a0 = den[1]
        A = ((-a0,),)
        B = (1.0,)
        C = (padded[1] - direct * a0,)
    else:
        a1, a0 = den[1], den[2]
        A = ((0.0, 1.0), (-a0, -a1))
        B = (0.0, 1.0)
        C = (padded[2] - direct * a0, padded[1] - direct * a1)
    return TransferFunction(num, den, order, A, B, C, direct)


def poles(system):
    """Return the continuous-time poles as complex values."""
    return _poly_roots(system.denominator)


def zeros(system):
    """Return finite zeros; a nonzero constant numerator has no finite zeros."""
    return _poly_roots(system.numerator)


def state_space(system):
    """Return a controllable companion realization (A, B, C, D)."""
    return {"A": system.A, "B": system.B, "C": system.C, "D": system.D}


def routh_hurwitz(system):
    """Return the first/second-order Routh array and stability classification.

    For a monic second-order denominator s²+a1*s+a0, stability requires
    a1>0 and a0>0. A zero first-column entry is classified as marginal;
    higher-order auxiliary-polynomial handling is intentionally out of scope.
    """
    if system.order == 1:
        a0 = system.denominator[1]
        table = ((1.0,), (a0,))
        status = "stable" if a0 > 0 else ("marginal" if a0 == 0 else "unstable")
    else:
        a1, a0 = system.denominator[1:]
        table = ((1.0, a0), (a1, 0.0), (a0,))
        status = "unstable" if a0 < 0 or a1 < 0 else (
            "marginal" if a0 == 0 or a1 == 0 else "stable"
        )
    first = tuple(row[0] for row in table)
    return {"table": table, "first_column": first, "stability": status,
            "asymptotically_stable": status == "stable"}


def negative_feedback(system, feedback_gain=1.0):
    """Close a scalar feedback path around the plant: G/(1 + H*G).

    feedback_gain is the constant H in a negative-feedback loop. The result
    is rejected if algebraic cancellation removes every dynamic denominator
    term or makes the closed-loop model improper.
    """
    gain = finite(feedback_gain, "feedback_gain")
    den = list(system.denominator)
    num = [0.0] * (len(den) - len(system.numerator)) + list(system.numerator)
    closed_den = tuple(finite(a + gain * b, "closed-loop denominator coefficient")
                       for a, b in zip(den, num))
    return transfer_function(system.numerator, closed_den)


def _polyval(coefficients, value):
    result = 0j
    for coefficient in coefficients:
        result = result * value + coefficient
    return result


def frequency_response(system, omega_rad_s):
    """Evaluate G(j*omega); omega is in rad/s and may be zero."""
    omega = finite(omega_rad_s, "omega_rad_s")
    if omega < 0:
        raise ValueError("omega_rad_s must be nonnegative")
    point = complex(0.0, omega)
    numerator = _polyval(system.numerator, point)
    denominator = _polyval(system.denominator, point)
    if denominator == 0:
        raise ZeroDivisionError("frequency lies on a pole")
    value = numerator / denominator
    magnitude = abs(value)
    values = (value.real, value.imag, magnitude, phase(value))
    if not all(isfinite(x) for x in values):
        raise ValueError("frequency response is nonfinite")
    return FrequencyResponse(omega, *values)


def frequency_sweep(system, start_rad_s, stop_rad_s, samples=80):
    """Log-spaced frequency response; both endpoints must be positive."""
    start = positive(start_rad_s, "start_rad_s")
    stop = positive(stop_rad_s, "stop_rad_s")
    samples = count(samples, "samples", 2)
    if stop < start:
        raise ValueError("stop_rad_s must be >= start_rad_s")
    if samples > 2000:
        raise ValueError("samples must not exceed 2000")
    lo, span = log(start), log(stop) - log(start)
    return tuple(frequency_response(system, exp(lo + span * i / (samples - 1)))
                 for i in range(samples))


def simulate_response(system, duration, step_size, *, kind="step"):
    """Simulate zero-state unit-step or unit-impulse response with RK4.

    The impulse response is its regular t>=0 part. For a proper system with
    direct feedthrough D, the distributional impulse also contains D*delta(t);
    that weight is returned separately as impulse_weight.
    """
    duration = positive(duration, "duration")
    requested_step = positive(step_size, "step_size")
    if kind not in ("step", "impulse"):
        raise ValueError("kind must be 'step' or 'impulse'")
    ratio = duration / requested_step
    if not isfinite(ratio) or ratio > 20000:
        raise ValueError("response grid must not exceed 20001 samples")
    steps = max(1, ceil(ratio))
    h = duration / steps
    n = system.order
    x = [0.0] * n
    if kind == "impulse":
        x = list(system.B)

    def rhs(state):
        if n == 1:
            value = system.A[0][0] * state[0]
            if kind == "step":
                value += system.B[0]
            return (finite(value, "state derivative"),)
        first = state[1]
        second = system.A[1][0] * state[0] + system.A[1][1] * state[1]
        if kind == "step":
            second += system.B[1]
        return (finite(first, "state derivative"), finite(second, "state derivative"))

    def shifted(state, slope, factor):
        return [finite(value + factor * derivative, "state") for value, derivative in zip(state, slope)]

    def output(state):
        value = sum(c * v for c, v in zip(system.C, state))
        if kind == "step":
            value += system.D
        return finite(value, "response")

    times = [0.0]
    values = [output(x)]
    for index in range(steps):
        k1 = rhs(x)
        k2 = rhs(shifted(x, k1, h / 2))
        k3 = rhs(shifted(x, k2, h / 2))
        k4 = rhs(shifted(x, k3, h))
        x = [finite(v + h * (a + 2*b + 2*c + d) / 6.0, "state")
             for v, a, b, c, d in zip(x, k1, k2, k3, k4)]
        times.append(duration if index == steps - 1 else (index + 1) * h)
        values.append(output(x))
    return ResponseResult(tuple(times), tuple(values), kind, h,
                          system.D if kind == "impulse" else 0.0)
