"""Cartesian fluid kinematics, SI; no flow dynamics or field fitting."""
from ..math._validation import finite, count

def _vec(v, n):
    v = tuple(v)
    if len(v) != n:
        raise ValueError(f'Expected {n} components')
    return tuple(finite(x) for x in v)

def material_derivative(velocity, gradient, local):
    """Scalar Df/Dt, using the supplied spatial gradient and local derivative."""
    u, g = _vec(velocity, 3), _vec(gradient, 3)
    return finite(finite(local) + sum(a*b for a,b in zip(u,g)))

def diagnostics(velocity, gradient, local=(0,0,0)):
    """J[i,j]=du_i/dx_j, flattened row-major. Return SI components."""
    u, J, t = _vec(velocity,3), _vec(gradient,9), _vec(local,3)
    conv = tuple(finite(sum(J[3*i+j]*u[j] for j in range(3))) for i in range(3))
    return {'acceleration': tuple(finite(a+b) for a,b in zip(t,conv)),
            'local': t, 'convective': conv,
            'divergence': finite(J[0]+J[4]+J[8]),
            'vorticity': tuple(finite(a-b) for a,b in ((J[7],J[5]),(J[2],J[6]),(J[3],J[1]))),
            'strain': tuple(finite(J[3*i+j]/2+J[3*j+i]/2) for i in range(3) for j in range(3)),
            'spin': tuple(finite(J[3*i+j]/2-J[3*j+i]/2) for i in range(3) for j in range(3))}

def affine_field(offset, gradient, local=(0,0,0)):
    """Return callback u(x,t)=offset+J*x+local*t, globally affine."""
    b,J,c = _vec(offset,3),_vec(gradient,9),_vec(local,3)
    def field(x,t):
        x,t = _vec(x,3),finite(t)
        return tuple(finite(b[i]+sum(J[3*i+j]*x[j] for j in range(3))+c[i]*t) for i in range(3))
    return field

def streamfunction_2d(x,y,coefficients):
    """psi=c+a*x+b*y+q*x^2+r*x*y+s*y^2; u=psi_y,v=-psi_x."""
    x,y=finite(x),finite(y)
    c,a,b,q,r,s=_vec(coefficients,6)
    return {'psi':finite(c+a*x+b*y+q*x*x+r*x*y+s*y*y),
            'velocity':(finite(b+r*x+2*s*y),finite(-a-2*q*x-r*y),0.0),
            'gradient':(r,finite(2*s),0.0,finite(-2*q),-r,0.0,0.0,0.0,0.0)}

def circulation(points, velocities):
    """Closed directed polygon, endpoint samples; trapezoid per straight edge.
    Exact for affine velocity; no interpolation between separate curves.
    """
    p,u = [_vec(v,3) for v in points], [_vec(v,3) for v in velocities]
    if len(p)!=len(u) or len(p)<3:
        raise ValueError('At least three matching points and velocities required')
    from math import fsum
    return finite(fsum(finite(sum((u[i][j]/2+u[(i+1)%len(p)][j]/2)*(p[(i+1)%len(p)][j]-p[i][j]) for j in range(3))) for i in range(len(p))))

def trace(field, seed, time, step, steps, *, frozen=True):
    """Fixed-step classical RK4. Frozen time gives a streamline; otherwise pathline.
    step is signed integration parameter in seconds, not arc length.
    Return flattened xyz samples including seed, with no adaptive error estimate.
    """
    x = _vec(seed,3)
    t,h = finite(time),finite(step)
    n=count(steps,'steps')
    if h==0 or n>100000 or not isinstance(frozen,bool):
        raise ValueError('Nonzero step, 1..100000 steps, boolean frozen required')
    if not callable(field):
        raise ValueError('Field must be callable')
    result=list(x)
    def add(x,k,s):
        return tuple(finite(a+s*b) for a,b in zip(x,k))
    for i in range(n):
        a=t if frozen else finite(t+i*h)
        b=a if frozen else finite(a+h/2)
        d=a if frozen else finite(a+h)
        k1=_vec(field(x,a),3)
        k2=_vec(field(add(x,k1,h/2),b),3)
        k3=_vec(field(add(x,k2,h/2),b),3)
        k4=_vec(field(add(x,k3,h),d),3)
        x=tuple(finite(v+h*(a1/6+a2/3+a3/3+a4/6)) for v,a1,a2,a3,a4 in zip(x,k1,k2,k3,k4))
        result.extend(x)
    return result
