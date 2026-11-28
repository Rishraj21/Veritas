"""Constant-density statics and idealized compressible hydrostatics (SI)."""
from math import exp, log1p, sin, pi
from dataclasses import dataclass
from collections.abc import Iterable


def f(x):
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        raise ValueError('Expected finite real number')
    from math import isfinite
    if not isfinite(x):
        raise ValueError('Expected finite real number')
    return float(x)


def p(x):
    x = f(x)
    if x <= 0: raise ValueError('Expected positive number')
    return x


def nn(x):
    x = f(x)
    if x < 0: raise ValueError('Expected nonnegative number')
    return x


@dataclass(frozen=True, slots=True)
class PressurePath:
    delta: float
    pressure: float


def pressure_path(segments: Iterable, surface_pressure=0., g=9.80665):
    """Stream (density, upward elevation change) pairs; no interface jumps."""
    g = p(g); initial = f(surface_pressure); total = correction = 0.
    for rho, dz in segments:
        term = f(-p(rho)*g*f(dz))
        updated = f(total+term)
        correction = f(correction + ((total-updated)+term if abs(total)>=abs(term) else (term-updated)+total))
        total = updated
    delta = f(total+correction)
    return PressurePath(delta, f(initial+delta))


def gas_pressure(p0, dz, gas_constant, temperature, lapse=0., g=9.80665):
    """Ideal gas with T(z)=temperature+lapse*dz; positive absolute pressure."""
    p0, dz, R, T, L, g = p(p0), f(dz), p(gas_constant), p(temperature), f(lapse), p(g)
    x = f(L*dz/T)
    if x <= -1: raise ValueError('Temperature must stay positive')
    factor = log1p(x)/x if x else 1.
    try: return p(p0*exp(-g*dz/R/T*factor))
    except OverflowError as exc: raise ValueError('Pressure overflow') from exc


def liquid_pressure_change(rho, depth, bulk_modulus, g=9.80665):
    """Idealized constant bulk modulus, signed downward depth."""
    K = p(bulk_modulus); x = f(p(rho)*p(g)*f(depth)/K)
    if x >= 1: raise ValueError('Constant-K model singularity')
    return f(-K*log1p(-x))


def plane_force(area, centroid_pressure):
    """Signed net normal force on a fully wetted plane, linear pressure."""
    return f(p(area)*f(centroid_pressure))


def plane_moment(rho, inertia, angle, g=9.80665):
    """Signed first moment of pressure about centroid, downhill coordinate."""
    angle = f(angle)
    if not 0 <= angle <= pi/2: raise ValueError('Angle must be in [0, pi/2]')
    return f(p(rho)*p(g)*nn(inertia)*sin(angle))


def pressure_offset(force, moment):
    """Downhill offset from centroid; undefined when resultant is zero."""
    force = f(force)
    if not force: raise ValueError('Zero resultant has no unique pressure center')
    return f(f(moment)/force)


def floating_fraction(body_density, fluid_density):
    """Uniform body at a free surface, negligible gas buoyancy."""
    ratio = p(body_density)/p(fluid_density)
    if ratio > 1: raise ValueError('Body cannot float in this fluid')
    return f(ratio)


def metacentric_height(kb, kg, inertia, volume):
    """Initial small-angle stability only, common vertical datum and heel axis."""
    return f(f(kb)-f(kg)+nn(inertia)/p(volume))


def translating_pressure_change(rho, dx, dz, ax, az, g=9.80665):
    """Constant acceleration, z upward, gravity downward."""
    return f(-p(rho)*(f(ax)*f(dx)+(p(g)+f(az))*f(dz)))


def rotation_level_change(omega, r1, r2, g=9.80665):
    """Rigid-body rotation, vertical axis; free surface level difference."""
    w, a, b = f(omega), nn(r1), nn(r2)
    return f(w*w*(b-a)*(b+a)/(2*p(g)))


def _gate(rho, width, length, top_depth, g):
    rho, b, L, d, g = p(rho), p(width), p(length), f(top_depth), p(g)
    wet = min(L, max(0., f(d+L)))
    a = max(0., d)
    F = f(rho*g*b*wet*(a+wet/2))
    return F, L-wet, wet, a


def partial_gate_force(rho, width, length, top_depth, g=9.80665):
    """Vertical rectangle; top depth signed downward, zero net surface pressure."""
    return _gate(rho, width, length, top_depth, g)[0]


def partial_gate_center(rho, width, length, top_depth, g=9.80665):
    """Center of pressure measured down from physical gate top (m)."""
    F, dry, wet, a = _gate(rho, width, length, top_depth, g)
    if not F: raise ValueError('Dry gate or zero resultant')
    return f(dry+wet*((a/2+wet/3)/(a+wet/2)))


def quarter_arc_horizontal(rho, width, radius, center_depth, g=9.80665):
    """Inward horizontal component magnitude, lower-right circular quadrant."""
    R = p(radius)
    return f(p(rho)*p(g)*p(width)*R*(nn(center_depth)+R/2))


def quarter_arc_vertical(rho, width, radius, center_depth, g=9.80665):
    """Upward inward component magnitude, lower-right circular quadrant."""
    R = p(radius)
    return f(p(rho)*p(g)*p(width)*R*(nn(center_depth)+pi*R/4))


def layered_buoyancy(rho1, volume1, rho2, volume2, g=9.80665):
    """Upward force for two specified displaced volumes; gas neglected."""
    return f(p(g)*(p(rho1)*nn(volume1)+p(rho2)*nn(volume2)))


def layered_buoyancy_center(rho1, volume1, z1, rho2, volume2, z2):
    """Density-weighted vertical centroid, common upward datum."""
    m1, m2 = f(p(rho1)*nn(volume1)), f(p(rho2)*nn(volume2))
    z1, z2 = f(z1), f(z2)
    total = f(m1+m2)
    if not total: raise ValueError('Zero displaced mass')
    return f((m1/total)*z1+(m2/total)*z2)


def manometer_three(surface_pressure, rho1, dz1, rho2, dz2, rho3, dz3, g=9.80665):
    """Three connected segments; unused segments have zero elevation change."""
    return pressure_path(((rho1,dz1),(rho2,dz2),(rho3,dz3)),surface_pressure,g).pressure


def _tank_depths(mean, height, rise):
    # Depth is max(0, rim-rise*(1-u)); u uniform in [0,1].
    mean, H, q = nn(mean), p(height), nn(rise)
    if mean > H: raise ValueError('Initial depth exceeds tank height')
    if not mean: return 0., 0.
    rim = min(H, f(mean+q/2) if mean>=q/2 else f(q**0.5*(2*mean)**0.5))
    retained = rim-q/2 if rim>=q else (rim/q)*rim/2
    return rim, min(mean,nn(retained))


def _rotating_tank(radius, height, initial_depth, omega, g):
    R, w = p(radius), f(omega)
    q = f((w*R)**2/(2*p(g)))
    rim, retained = _tank_depths(initial_depth,height,q)
    return R, rim, retained, q


def rotating_tank_rim(radius, height, initial_depth, omega, g=9.80665):
    """Final rim depth (m), open cylinder, after any overflow."""
    return _rotating_tank(radius,height,initial_depth,omega,g)[1]


def rotating_tank_retained(radius, height, initial_depth, omega, g=9.80665):
    """Retained liquid volume (m³), including dry center and spill."""
    R, _, retained, _ = _rotating_tank(radius,height,initial_depth,omega,g)
    return f(pi*R*R*retained)


def rotating_tank_spill(radius, height, initial_depth, omega, g=9.80665):
    R, _, retained, _ = _rotating_tank(radius,height,initial_depth,omega,g)
    return f(pi*R*R*max(0.,initial_depth-retained))


def rotating_tank_dry_radius(radius, height, initial_depth, omega, g=9.80665):
    R, rim, _, q = _rotating_tank(radius,height,initial_depth,omega,g)
    if not initial_depth: return R
    return f(R*(max(0.,1-rim/q)**0.5)) if q else 0.


def translating_tank_retained(length, width, height, initial_depth, ax, g=9.80665):
    """Open rectangular tank with horizontal acceleration along length."""
    L, b = p(length), p(width)
    _, retained = _tank_depths(initial_depth,height,f(abs(f(ax))*L/p(g)))
    return f(L*b*retained)


@dataclass(frozen=True, slots=True)
class SurfaceLoad:
    fx: float
    fz: float
    moment: float


def polyline_load(points, rho, width, g=9.80665):
    """Extruded directed x,z polyline; fluid on right, z=0 free surface.

    Returns signed force in x/z (N) and x*Fz-z*Fx moment (N m)
    about the origin. Piecewise-linear geometry, zero net surface pressure.
    """
    gamma_b = f(p(rho)*p(g)*p(width))
    it = iter(points)
    try:
        x0, z0 = next(it)
    except StopIteration as exc:
        raise ValueError('At least two points required') from exc
    x0, z0 = f(x0), f(z0)
    totals, corrections = [0.]*3, [0.]*3
    count = 0
    for x1, z1 in it:
        x1, z1 = f(x1), f(z1)
        count += 1
        a, c, b, d = x0, z0, x1, z1
        x0, z0 = x1, z1
        if c >= 0 and d >= 0: continue
        if c > 0:
            a, c = f(a+(b-a)*(c/(c-d))), 0.
        elif d > 0:
            b, d = f(a+(b-a)*(c/(c-d))), 0.
        dx, dz = f(b-a), f(d-c)
        h0, h1 = -c, -d
        h = f(h0+h1)
        if not h: continue
        t = (h0/h+2*(h1/h))/3
        k = f(gamma_b*(h/2))
        fx, fz = f(-dz*k), f(dx*k)
        moment = f((a+t*dx)*fz-(c+t*dz)*fx)
        for i, term in enumerate((fx,fz,moment)):
            old = totals[i]; new = f(old+term)
            corrections[i] = f(corrections[i]+((old-new)+term if abs(old)>=abs(term) else (term-new)+old))
            totals[i] = new
    if not count: raise ValueError('At least two points required')
    return SurfaceLoad(*(f(t+c) for t,c in zip(totals,corrections)))


def _prism(area, bottom, top, upper_depth, rho_upper, rho_lower):
    A, lo, hi, H = p(area), f(bottom), f(top), p(upper_depth)
    ru, rl = p(rho_upper), p(rho_lower)
    if hi <= lo: raise ValueError('Top must exceed bottom')
    if rl < ru: raise ValueError('Lower liquid must not be lighter than upper liquid')
    def part(a,b,r):
        return (f(r*A*f(b-a)), f(a/2+b/2)) if b>a else (0.,0.)
    m1,z1 = part(max(lo,-H),min(hi,0.),ru)
    m2,z2 = part(lo,min(hi,-H),rl)
    return m1,z1,m2,z2


def prism_buoyancy(area, bottom, top, upper_depth, rho_upper, rho_lower, g=9.80665):
    """Vertical constant-area prism, free surface z=0, interface z=-upper_depth."""
    m1,_,m2,_ = _prism(area,bottom,top,upper_depth,rho_upper,rho_lower)
    return f(p(g)*f(m1+m2))


def prism_buoyancy_center(area, bottom, top, upper_depth, rho_upper, rho_lower):
    """Density-weighted displaced centroid elevation, not a unique point on force line."""
    m1,z1,m2,z2 = _prism(area,bottom,top,upper_depth,rho_upper,rho_lower)
    m = f(m1+m2)
    if not m: raise ValueError('Zero displaced mass')
    return f((m1/m)*z1+(m2/m)*z2)
