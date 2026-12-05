"""Planar statics, composite sections, contact and constant-acceleration motion in SI."""
from math import fsum, hypot

from ..math import solve_linear
from ..math._validation import finite, positive


def _pair(value):
    x, y = value
    return finite(x), finite(y)


def _direction(value):
    x, y = _pair(value)
    norm = positive(hypot(x, y), "direction magnitude")
    return x/norm, y/norm


def resultant(loads, couples=(), origin=(0, 0)):
    """Loads are (x,y,Fx,Fy). Counterclockwise couples are positive."""
    ox, oy = _pair(origin)
    xs, ys, moments = [], [], [finite(m, "couple") for m in couples]
    for x, y, fx, fy in loads:
        x, y = _pair((x,y))
        fx, fy = _pair((fx,fy))
        xs.append(fx)
        ys.append(fy)
        moments.append(finite((x-ox)*fy - (y-oy)*fx))
    return {"force": (finite(fsum(xs)), finite(fsum(ys))), "moment": finite(fsum(moments))}


def pin_roller(loads, pin, roller, roller_normal=(0,1), couples=()):
    """Bilateral pin and directional roller. Negative roller force implies pull-off for a unilateral support."""
    a = _pair(pin)
    x, y = _pair(roller)
    nx, ny = _direction(roller_normal)
    dx, dy = x-a[0], y-a[1]
    lever = dx*ny - dy*nx
    if abs(lever) <= 1e-14 * hypot(dx,dy):
        raise ValueError("Roller line of action has insufficient moment arm about the pin")
    external = resultant(loads, couples, a)
    r = finite(-external["moment"] / lever)
    fx, fy = external["force"]
    return {"pin_force": (finite(-fx-r*nx), finite(-fy-r*ny)),
            "roller_force": (finite(r*nx),finite(r*ny)), "roller_magnitude_signed": r}


def truss(joints, members, supports, loads):
    """Small determinate ideal planar truss. Loads are one (Fx,Fy) per joint.

    Members are zero-based joint pairs; supports are (joint,nx,ny) reactions.
    Positive member force is tensile. Return force residuals and backward error.
    """
    points = [_pair(point) for point in joints]
    n = len(points)
    if not 2 <= n <= 64 or len(set(points)) != n:
        raise ValueError("Supply 2–64 distinct planar joints")
    members, supports = list(members), list(supports)
    forces = [_pair(load) for load in loads]
    if len(forces) != n or len(members)+len(supports) != 2*n:
        raise ValueError("Need one force pair per joint and 2j = m + r")
    def index(i):
        if type(i) is not int or not 0 <= i < n:
            raise ValueError("Invalid zero-based joint index")
        return i

    matrix = [[0.0] * (2*n) for _ in range(2*n)]
    edges = set()
    for k,(a,b) in enumerate(members):
        a, b = index(a), index(b)
        edge = tuple(sorted((a,b)))
        if a == b or edge in edges:
            raise ValueError("Members must connect distinct joints without duplication")
        edges.add(edge)
        ux, uy = _direction((points[b][0]-points[a][0],points[b][1]-points[a][1]))
        matrix[2*a][k], matrix[2*a+1][k] = ux, uy
        matrix[2*b][k], matrix[2*b+1][k] = -ux, -uy
    for k,(i,dx,dy) in enumerate(supports, len(members)):
        i = index(i)
        matrix[2*i][k], matrix[2*i+1][k] = _direction((dx,dy))
    rhs = [-f for force in forces for f in force]
    solved = solve_linear(matrix,rhs)
    return {"member_forces": solved.solution[:len(members)], "reactions": solved.solution[len(members):],
            "max_joint_residual": solved.residual_inf, "backward_error": solved.backward_error}


def composite_rectangles(rectangles):
    """Signed axis-aligned areas (center x,y,width,height,sign), sign ±1 for material/void."""
    parts = []
    for x,y,w,h,sign in rectangles:
        x,y = _pair((x,y))
        w,h = positive(w,"width"),positive(h,"height")
        if finite(sign) not in (-1,1):
            raise ValueError("Rectangle sign must be +1 or −1")
        parts.append((x,y,w,h,finite(sign*w*h)))
    area = positive(fsum(a for x,y,w,h,a in parts), "net area")
    ox, oy = parts[0][:2]
    cx = fsum(a*(x-ox) for x,y,w,h,a in parts)/area
    cy = fsum(a*(y-oy) for x,y,w,h,a in parts)/area
    ix = finite(fsum(a*(h*h/12+((y-oy)-cy)**2) for x,y,w,h,a in parts))
    iy = finite(fsum(a*(w*w/12+((x-ox)-cx)**2) for x,y,w,h,a in parts))
    ixy = finite(fsum(a*((x-ox)-cx)*((y-oy)-cy) for x,y,w,h,a in parts))
    if ix <= 0 or iy <= 0 or abs(ixy)/(ix**0.5) > (1+1e-12)*iy**0.5:
        raise ValueError("Signed rectangles give nonphysical centroidal area moments")
    return {"area":area, "centroid":(finite(ox+cx),finite(oy+cy)), "ix":ix, "iy":iy, "ixy":ixy}


def static_contact(tangential_load, normal_load, coefficient):
    """Closed unilateral contact with known positive compressive normal force."""
    tangent = finite(tangential_load)
    normal, mu = finite(normal_load), finite(coefficient)
    if normal < 0 or mu < 0:
        raise ValueError("Normal load and friction coefficient must be nonnegative")
    limit = finite(mu*normal)
    margin = finite(limit-abs(tangent))
    return {"required_friction":-tangent,"limit":limit,"margin":margin,"can_stick":margin>=0}


def particle_motion(mass, position, velocity, acceleration, duration):
    """Constant net force on a point mass. Return final state, net impulse and net work."""
    m, t = positive(mass,"mass"), finite(duration)
    if t < 0:
        raise ValueError("Elapsed time must be nonnegative")
    x,u,a = map(_pair,(position,velocity,acceleration))
    dv = tuple(finite(v*t) for v in a)
    dx = tuple(finite((v+change/2)*t) for v,change in zip(u,dv))
    return {"position":tuple(finite(p+d) for p,d in zip(x,dx)),
            "velocity":tuple(finite(v+d) for v,d in zip(u,dv)),
            "impulse":tuple(finite(m*d) for d in dv),
            "work":finite(m*fsum(v*d for v,d in zip(a,dx)))}
