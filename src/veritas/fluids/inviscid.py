"""Ideal constant-density inviscid models in Cartesian SI units."""
from math import atan2, hypot, log, pi, sqrt, fsum
from ..math._validation import finite, positive
from .kinematics import _vec

def _speed(v):
    v=finite(v)
    if v<0: raise ValueError('Speed must be nonnegative')
    return v

def bernoulli_pressure(p1,rho,v1,z1,v2,z2,g=9.80665):
    """Steady inviscid constant density, same streamline, gravity only."""
    rho,g=positive(rho,'density'),positive(g,'gravity')
    a,b=_speed(v1),_speed(v2)
    return finite(fsum((finite(p1),rho*(a-b)*(a/2+b/2),rho*g*(finite(z1)-finite(z2)))))

def stagnation_pressure(p,rho,speed):
    v=_speed(speed)
    return finite(finite(p)+positive(rho,'density')*(v/2)*v)

def grade_lines(p,rho,speed,z,g=9.80665):
    """Return (hydraulic grade, energy grade), m relative to supplied datum."""
    g=positive(g,'gravity')
    v=_speed(speed)
    h=finite(finite(p)/positive(rho,'density')/g+finite(z))
    return (h,finite(h+(v/2)*v/g))

def torricelli_speed(head,g=9.80665):
    """Ideal large reservoir with equal surface/exit pressure."""
    h=finite(head)
    if h<0: raise ValueError('Head must be nonnegative')
    return finite(sqrt(positive(g,'gravity'))*sqrt(h)*sqrt(2))

def euler_pressure_gradient(rho,acceleration,g=9.80665):
    """Gravity acts in -z direction; supplied material acceleration; Pa/m."""
    a=_vec(acceleration,3)
    rho,g=positive(rho,'density'),positive(g,'gravity')
    return tuple(finite(-rho*v) for v in (a[0],a[1],finite(a[2]+g)))

def potential_flow(x,y,uniform=(0,0),elements=()):
    """2D superposition. Elements (kind,cx,cy,strength): source, vortex, doublet.
    Source strength Q and CCW circulation Gamma m²/s; x-directed doublet K m³/s,
    defined by complex potential K/(z-z0). Log reference length 1 m.
    Returns u,v,phi,psi; angles use principal branch. Singular centers excluded.
    """
    x,y=finite(x),finite(y)
    u,v=_vec(uniform,2)
    rows=[(u,v,finite(u*x+v*y),finite(u*y-v*x))]
    for kind,cx,cy,strength in elements:
        dx,dy=finite(x-finite(cx)),finite(y-finite(cy))
        R=positive(hypot(dx,dy),'distance to singularity')
        c,s=dx/R,dy/R
        k=finite(strength)
        if kind=='source':
            k/=2*pi
            row=(k/R*c,k/R*s,k*log(R),k*atan2(dy,dx))
        elif kind=='vortex':
            k/=2*pi
            row=(-k/R*s,k/R*c,k*atan2(dy,dx),-k*log(R))
        elif kind=='doublet':
            q=k/R/R
            row=(q*(s*s-c*c),-2*q*c*s,k/R*c,-k/R*s)
        else: raise ValueError('Unknown potential element')
        rows.append(tuple(finite(a) for a in row))
    u,v,phi,psi=(finite(fsum(col)) for col in zip(*rows))
    return dict(u=u,v=v,phi=phi,psi=psi)

def cylinder_flow(x,y,radius,speed,circulation=0):
    """Exterior ideal circular cylinder, uniform flow +x; positive circulation CCW.
    Returns Cartesian velocity, streamfunction (zero on wall) and Cp without gravity.
    """
    x,y=finite(x),finite(y)
    a,U=positive(radius,'radius'),positive(speed,'freestream speed')
    R=hypot(x,y)
    if R<a: raise ValueError('Point inside cylinder')
    c,s=x/R,y/R
    k=(a/R)**2
    G=finite(circulation)/(2*pi)
    vr=U*(1-k)*c
    vt=-U*(1+k)*s+G/R
    u,v=finite(vr*c-vt*s),finite(vr*s+vt*c)
    return dict(u=u,v=v,psi=finite(U*y*(1-k)-G*(log(R)-log(a))),
                cp=finite(1-(hypot(u,v)/U)**2))
