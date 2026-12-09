"""Closed-form continuous-member vibration frequencies and mode shapes (SI)."""
from math import cos, cosh, pi, sin, sinh, sqrt, isfinite

_CANT = (1.875104068711961, 4.694091132974174, 7.854757438237612,
         10.995540734875467, 14.13716839104647, 17.27875953208824,
         20.42035225104125, 23.56194490180644)
_CLAMP = (4.730040744862704, 7.853204624095838, 10.99560783800167,
          14.137165491257, 17.278759657399, 20.420352245626,
          23.56194490204, 26.7035375555)
_SAMPLES = tuple(i / 40 for i in range(41))


def _finite(value, name):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not isfinite(value):
        raise ValueError(f"{name} must be finite")
    return float(value)


def _positive(value, name):
    value = _finite(value, name)
    if value <= 0:
        raise ValueError(f"{name} must be positive")
    return value


def _beam_shape(lam, x, boundary):
    e, z = __import__("math").exp(-lam), lam*x
    e2, co, si = e*e, cos(lam), sin(lam)
    if boundary == "cantilever":
        s = (1 + e2 + 2*co*e) / (1 - e2 + 2*si*e)
    elif boundary == "fixed-fixed":
        s = (1 + e2 - 2*co*e) / (1 - e2 - 2*si*e)
    elif boundary == "free-free":
        s = -(1 + e2 - 2*co*e) / (1 - e2 - 2*si*e)
    else:
        return sin(z)
    ep, em = __import__("math").exp(z), __import__("math").exp(-z)
    if boundary == "free-free":
        return ((1+s)*ep + (1-s)*em)/2 + cos(z) + s*sin(z)
    return ((1-s)*ep + (1+s)*em)/2 - cos(z) + s*sin(z)


def continuous_modes(model):
    """Return analytical natural frequencies and sampled, peak-normalized modes.

    count is the number of elastic modes requested (1..8); rigid-body modes
    are additionally returned for free-free rods, shafts and beams.
    """
    if not isinstance(model, dict):
        raise ValueError("Model must be a dictionary")
    kind = model.get("kind")
    length = _positive(model.get("length"), "length")
    count = model.get("count", 4)
    if isinstance(count, bool) or not isinstance(count, int) or not 1 <= count <= 8:
        raise ValueError("count must be an integer from 1 to 8 elastic modes")
    boundary = model.get("boundary", "simply-supported" if kind == "beam" else "fixed-fixed")
    wave_speed = frequency_scale = None
    modes = []
    if kind == "string":
        tension = _positive(model.get("tension"), "tension")
        mu = _positive(model.get("linear_density"), "linear_density")
        if boundary not in ("fixed-fixed", "fixed-free"):
            raise ValueError("String boundary must be fixed-fixed or fixed-free")
        wave_speed = sqrt(tension / mu)
        equation = "mu*y_tt = T*y_xx"
        description = "Uniform taut string; small transverse motion, constant tension and linear density."
    elif kind in ("rod", "shaft"):
        density = _positive(model.get("density"), "density")
        if boundary not in ("fixed-fixed", "fixed-free", "free-free"):
            raise ValueError("Rod/shaft boundary must be fixed-fixed, fixed-free or free-free")
        if kind == "rod":
            wave_speed = sqrt(_positive(model.get("youngs_modulus"), "youngs_modulus") / density)
            equation = "rho*A*u_tt = E*A*u_xx"
            description = "Uniform prismatic elastic rod; linear longitudinal motion, constant E, area and density."
        else:
            wave_speed = sqrt(_positive(model.get("shear_modulus"), "shear_modulus") / density)
            equation = "rho*J*theta_tt = G*J*theta_xx"
            description = "Uniform circular shaft in Saint-Venant torsion; constant G, polar second moment and density."
    elif kind == "beam":
        E = _positive(model.get("youngs_modulus"), "youngs_modulus")
        rho = _positive(model.get("density"), "density")
        area = _positive(model.get("area"), "area")
        inertia = _positive(model.get("second_moment"), "second_moment")
        if boundary not in ("simply-supported", "cantilever", "fixed-fixed", "free-free"):
            raise ValueError("Beam boundary must be simply-supported, cantilever, fixed-fixed or free-free")
        frequency_scale = sqrt(E * inertia / (rho * area))
        equation = "rho*A*y_tt + E*I*y_xxxx = 0"
        description = "Uniform slender Euler-Bernoulli beam; small deflection, no shear deformation or rotary inertia."
    else:
        raise ValueError("kind must be string, rod, shaft or beam")

    def add(index, lam, shape_fn, rigid=False, harmonic=None):
        raw = [shape_fn(x) for x in _SAMPLES]
        peak = max(abs(v) for v in raw)
        shape = [v / peak for v in raw] if peak else raw
        omega = 0.0 if rigid else (
            lam * lam * frequency_scale / (length * length)
            if kind == "beam" else lam * wave_speed / length
        )
        if not isfinite(omega):
            raise ValueError("Unrepresentable natural frequency")
        modes.append({
            "index": len(modes), "harmonic": index if harmonic is None else harmonic,
            "family": "rigid-body" if rigid else "elastic", "rigid_body": rigid,
            "dimensionless_root": lam, "beta_per_m": lam / length,
            "omega_rad_s": omega, "frequency_hz": omega / (2*pi),
            "shape_samples": [{"x_over_L": x, "amplitude": v}
                              for x, v in zip(_SAMPLES, shape)],
        })

    if kind == "string":
        for n in range(1, count + 1):
            lam = n*pi if boundary == "fixed-fixed" else (n - .5)*pi
            add(n, lam, lambda x, lam=lam: sin(lam*x), harmonic=n)
    elif kind in ("rod", "shaft"):
        if boundary == "free-free":
            add(0, 0.0, lambda x: 1.0, rigid=True, harmonic="rigid translation/rotation")
        for n in range(1, count + 1):
            lam = (n - .5)*pi if boundary == "fixed-free" else n*pi
            shape = (lambda x, lam=lam: cos(lam*x)) if boundary == "free-free" else (
                lambda x, lam=lam: sin(lam*x))
            add(n, lam, shape, harmonic=n)
    else:
        if boundary == "free-free":
            add(0, 0.0, lambda x: 1.0, rigid=True, harmonic="rigid translation")
            add(1, 0.0, lambda x: x, rigid=True, harmonic="rigid rotation")
        roots = _CANT if boundary == "cantilever" else _CLAMP
        for n in range(1, count + 1):
            lam = n*pi if boundary == "simply-supported" else roots[n-1]
            add(n, lam, lambda x, lam=lam: _beam_shape(lam, x, boundary), harmonic=n)

    return {
        "kind": kind, "boundary": boundary, "length": length,
        "count_elastic_modes": count, "wave_speed_m_per_s": wave_speed,
        "beam_frequency_scale_m2_per_s": frequency_scale,
        "equation": equation, "description": description,
        "assumptions": [
            "Uniform, prismatic, linear-elastic member with constant properties.",
            "Small-amplitude free vibration; no damping, forcing, attachments or distributed foundation.",
            "Euler-Bernoulli beam model neglects shear deformation and rotary inertia.",
            "Frequencies are natural frequencies in rad/s and Hz; mode-shape sign and scale are arbitrary.",
        ],
        "modes": modes,
    }
