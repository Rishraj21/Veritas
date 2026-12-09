"""Linear single-degree-of-freedom vibration models, SI units."""
from math import sqrt, exp, expm1, sin, cos, hypot, atan2, pi, log
from ..math._validation import finite, positive, count


def _nonnegative(x, name):
    x = finite(x, name)
    if x < 0:
        raise ValueError(f"{name} must be nonnegative")
    return x


def _parameters(m, c, k):
    m, c, k = positive(m, "mass"), _nonnegative(c, "damping"), positive(k, "stiffness")
    w2 = positive(k/m, "frequency squared")
    a = finite((c/m)/2, "decay rate")
    return m, c, k, w2, sqrt(w2), a


def natural_properties(m, c, k):
    """Undamped frequency rad/s and Hz, critical damping, damping ratio."""
    m, c, k, w2, w, a = _parameters(m, c, k)
    return dict(omega_n=w, frequency_hz=w/(2*pi), critical_damping=finite(2*(m*w)),
                damping_ratio=finite(a/w),
                omega_d=sqrt(w-a)*sqrt(w+a) if a < w else None)


def free_response(m, c, k, x0, v0, t):
    """Exact homogeneous response about static equilibrium, t >= 0."""
    m, c, k, w2, w, a = _parameters(m, c, k)
    x0, v0, t = finite(x0), finite(v0), _nonnegative(t, "time")
    if t == 0:
        x, v = x0, v0
    else:
        if a < w:
            q = sqrt(w-a)*sqrt(w+a)
            z = finite(q*t)
            e = exp(-a*t)
            C = e*cos(z)
            S = e*(sin(z)/q if q else t)
        elif a == w:
            C = exp(-a*t)
            S = C*t
        else:
            q = sqrt(a-w)*sqrt(a+w)
            b = finite(a+q)
            E = exp(-(w2/b)*t)
            C = (E+exp(-b*t))/2
            S = E*(-expm1(-2*q*t))/(2*q) if q else E*t
        x = finite(x0*C+(v0+a*x0)*S)
        v = finite(v0*C-(w2*x0+a*v0)*S)
    return dict(displacement=x, velocity=v, acceleration=finite(-2*a*v-w2*x))


def harmonic_response(m, c, k, omega, force):
    """Steady particular response to F*cos(omega*t); no initial transient."""
    m, c, k, w2, w, a = _parameters(m, c, k)
    omega, force = _nonnegative(omega, "excitation frequency"), _nonnegative(force, "force amplitude")
    r = finite(omega/w)
    # Dimensionless dynamic stiffness, factored difference near resonance.
    re = finite((1-r)*(1+r))
    im = finite(2*(a/w)*r)
    den = positive(hypot(re, im), "dynamic stiffness (undamped resonance is singular)")
    gain = finite(1/den)
    tr = finite(hypot(1, im)/den)
    X = finite((force/k)*gain)
    return dict(displacement_amplitude=X, phase_lag=atan2(im, re),
                magnification=gain, force_transmissibility=tr,
                base_displacement_transmissibility=tr,
                relative_base_transmissibility=finite((r/den)*r))


def step_response(m, c, k, force, t):
    """Constant force switched on at t=0; initially at rest, signed force."""
    m, c, k, *_ = _parameters(m, c, k)
    offset = finite(finite(force)/k)
    r = free_response(m, c, k, -offset, 0, t)
    return dict(displacement=finite(offset+r["displacement"]),
                velocity=r["velocity"], acceleration=r["acceleration"])


def impulse_response(m, c, k, impulse, t):
    """Ideal instantaneous signed impulse N s applied to initially resting mass."""
    m, c, k, *_ = _parameters(m, c, k)
    return free_response(m, c, k, 0, finite(finite(impulse)/m), t)


def logarithmic_decrement(first, last, cycles=1):
    """Same-sign peak magnitudes, separated by whole periods of free decay."""
    first, last = positive(first, "first peak"), positive(last, "last peak")
    cycles = count(cycles, "cycles")
    if last > first:
        raise ValueError("Last peak cannot exceed first peak")
    delta = (log(first)-log(last))/cycles
    return dict(decrement=delta, damping_ratio=delta/hypot(2*pi, delta))
