"""Cartesian fluid kinematics in SI; local derivatives are supplied by the caller."""
from math import isfinite

def finite(x):
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not isfinite(x):
        raise ValueError("Expected finite real")
    return float(x)

def vec(x, n):
    if len(x) != n:
        raise ValueError("Invalid vector shape")
    return [finite(v) for v in x]

def mat(g, n):
    if len(g) != n:
        raise ValueError("Invalid matrix shape")
    return [vec(r, n) for r in g]

def dot(a, b):
    return finite(sum(v*w for v,w in zip(a,b)))

def diagnostics(velocity, gradient, local=(0,0,0)):
    """Gradient rows are velocity components, columns are spatial coordinates."""
    u,g,t=vec(velocity,3),mat(gradient,3),vec(local,3)
    return {
        "acceleration":[finite(t[i]+dot(r,u)) for i,r in enumerate(g)],
        "divergence":finite(sum(g[i][i] for i in range(3))),
        "vorticity":[finite(g[2][1]-g[1][2]),finite(g[0][2]-g[2][0]),finite(g[1][0]-g[0][1])],
        "strain":[[finite(v/2+g[j][i]/2) for j,v in enumerate(r)] for i,r in enumerate(g)],
        "spin":[[finite(v/2-g[j][i]/2) for j,v in enumerate(r)] for i,r in enumerate(g)]
    }

def material_derivative(velocity, gradient, local=0):
    return finite(finite(local)+dot(vec(velocity,3),vec(gradient,3)))

def stream_velocity(x,y,c):
    """u=psi_y, v=-psi_x; psi=a*x+b*y+d*x*x/2+e*x*y+f*y*y/2."""
    x,y=finite(x),finite(y)
    a,b,d,e,f=vec(c,5)
    return [finite(b+e*x+f*y),finite(-a-d*x-e*y)]

def circulation(points, velocity):
    """Closed polygon, trapezoidal line integral; exact for affine velocity."""
    if len(points)<3:
        raise ValueError("Need at least three vertices")
    p=[vec(x,2) for x in points]
    total=0.
    for a,b in zip(p,p[1:]+p[:1]):
        u,v=vec(velocity(a),2),vec(velocity(b),2)
        total=finite(total+dot([u[i]/2+v[i]/2 for i in range(2)],[b[i]-a[i] for i in range(2)]))
    return total

def trace(field,start,time,step,steps,frozen=False):
    """Fixed-step RK4; frozen=True traces instantaneous streamlines, otherwise pathlines."""
    x=vec(start,2); time,step=finite(time),finite(step)
    if not step or isinstance(steps,bool) or not isinstance(steps,int) or not 0<=steps<=100000:
        raise ValueError("Invalid integration budget")
    out=[x]
    def add(a,b,h):
        return [finite(v+h*w) for v,w in zip(a,b)]
    for i in range(steps):
        t=time if frozen else finite(time+i*step)
        mid=t if frozen else finite(t+step/2)
        end=t if frozen else finite(t+step)
        k1=vec(field(x,t),2)
        k2=vec(field(add(x,k1,step/2),mid),2)
        k3=vec(field(add(x,k2,step/2),mid),2)
        k4=vec(field(add(x,k3,step),end),2)
        x=[finite(v+step*(k1[j]/6+k2[j]/3+k3[j]/3+k4[j]/6)) for j,v in enumerate(x)]
        out.append(x)
    return out
