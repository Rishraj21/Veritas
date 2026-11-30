"""Fixed control-volume balances; SI, outward area vectors."""
from math import fsum
from ..math._validation import finite, positive
from .kinematics import _vec

def _dot(a,b):
    return finite(fsum(x*y for x,y in zip(a,b)))

def _cross(a,b):
    return tuple(finite(a[i]*b[j]-a[j]*b[i]) for i,j in ((1,2),(2,0),(0,1)))

def port_balance(ports):
    """Each port: (density, outward area vector, velocity, pressure, position).
    Uniform port fields; pressure datum consistent with remaining forces.
    Returns outward fluxes and pressure force/moment ON fluid.
    """
    rows=[]
    for rho,A,u,p,r in ports:
        A,u,r=_vec(A,3),_vec(u,3),_vec(r,3)
        if not any(A): raise ValueError('Zero area')
        m=finite(positive(rho,'density')*_dot(A,u))
        F=tuple(finite(-finite(p)*a) for a in A)
        L=_cross(r,u); M=_cross(r,F)
        rows.append([m,*[finite(m*v) for v in u],*[finite(m*v) for v in L],*F,*M])
    if not rows: raise ValueError('At least one port required')
    v=[finite(fsum(col)) for col in zip(*rows)]
    return dict(mass_flux=v[0],momentum_flux=v[1:4],angular_flux=v[4:7],pressure_force=v[7:10],pressure_moment=v[10:13])

def mechanical_head(p,rho,speed,z,g=9.80665,alpha=1):
    g=positive(g,'gravity'); rho=positive(rho,'density')
    speed=finite(speed); alpha=finite(alpha)
    if speed<0 or alpha<1: raise ValueError('Speed >=0 and alpha >=1 required')
    return finite(finite(p)/rho/g+alpha*speed**2/(2*g)+finite(z))

def required_shaft_power(rho,Q,head1,head2,loss,g=9.80665):
    """Power delivered to fluid; negative for extraction, no efficiency correction."""
    Q,loss=finite(Q),finite(loss)
    if Q<0 or loss<0: raise ValueError('Nonnegative flow and loss required')
    return finite(positive(rho,'density')*positive(g,'gravity')*Q*(finite(head2)-finite(head1)+loss))


def control_volume_reaction(ports, mass_storage=0, momentum_storage=(0,0,0),
                            angular_storage=(0,0,0), known_force=(0,0,0),
                            known_moment=(0,0,0)):
    """Fixed CV. Storage rates supplied by caller; known forces exclude port pressure and walls.
    Returns mass residual and unknown wall-on-fluid loads plus fluid-on-wall reaction.
    Moments all about the same fixed origin. No geometry or closure enforcement.
    """
    v=port_balance(ports)
    ms=finite(mass_storage)
    S,T,F,M=(_vec(a,3) for a in (momentum_storage,angular_storage,known_force,known_moment))
    wall=[finite(fsum((S[i],v['momentum_flux'][i],-v['pressure_force'][i],-F[i]))) for i in range(3)]
    torque=[finite(fsum((T[i],v['angular_flux'][i],-v['pressure_moment'][i],-M[i]))) for i in range(3)]
    return dict(**v,mass_residual=finite(fsum((ms,v['mass_flux']))),
                wall_force=wall,wall_moment=torque,
                fluid_on_wall_force=[-x for x in wall],fluid_on_wall_moment=[-x for x in torque])
