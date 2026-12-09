"""Two translational masses, three linear springs; SI, no dependencies."""
from math import sqrt, hypot, sin, cos, isfinite


def _f(x):
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not isfinite(x):
        raise ValueError('Expected finite real number')
    return float(x)


def _nn(x):
    x = _f(x)
    if x < 0:
        raise ValueError('Expected nonnegative value')
    return x


def _pair(x):
    if len(x) != 2:
        raise ValueError('Expected two components')
    return [_f(v) for v in x]


def modes(m1, m2, k1, kc, k2):
    """Ascending eigenvalues and mass-normalized mode vectors (one per row)."""
    m1, m2 = _f(m1), _f(m2)
    if min(m1, m2) <= 0:
        raise ValueError('Masses must be positive')
    k1, kc, k2 = map(_nn, (k1, kc, k2))
    g1, c1, c2, g2 = map(_f, (k1/m1, kc/m1, kc/m2, k2/m2))
    a, d = _f(g1+c1), _f(g2+c2)
    s = max(a, d)
    if s == 0:
        lo, hi, hx, hy = 0., 0., 0., 1.
    else:
        a, d, b = a/s, d/s, -sqrt(c1/s)*sqrt(c2/s)
        h = (a+d)/2+hypot((a-d)/2,b)
        det = (g1/s)*(g2/s)+(g1/s)*(c2/s)+(g2/s)*(c1/s)
        lo, hi = _f(s*(det/h)), _f(s*h)
        if b == 0:
            hx, hy = (1.,0.) if a >= d else (0.,1.)
        elif a >= d:
            hx, hy = 1., b/(h-d)
        else:
            hx, hy = b/(h-a), 1.
        n = hypot(hx,hy)
        hx, hy = hx/n, hy/n
    phi = [[-hy/sqrt(m1), hx/sqrt(m2)], [hx/sqrt(m1), hy/sqrt(m2)]]
    return dict(eigenvalues=[lo,hi], omega=[sqrt(lo),sqrt(hi)], modes=phi)


def free_response(m1,m2,k1,kc,k2,x0,v0,t):
    """Undamped free motion, including linear drift of a rigid-body mode."""
    x0,v0,t = _pair(x0),_pair(v0),_nn(t)
    r = modes(m1,m2,k1,kc,k2)
    x,v = [0.,0.],[0.,0.]
    for w,p in zip(r['omega'],r['modes']):
        q = _f(sum(p[i]*m*x0[i] for i,m in enumerate((m1,m2))))
        u = _f(sum(p[i]*m*v0[i] for i,m in enumerate((m1,m2))))
        z = _f(w*t)
        C = cos(z)
        S = sin(z)/w if w else t
        qt,ut = _f(q*C+u*S),_f(u*C-q*w*sin(z))
        for i in range(2):
            x[i] = _f(x[i]+p[i]*qt)
            v[i] = _f(v[i]+p[i]*ut)
    return dict(displacement=x,velocity=v)


def harmonic_response(m1,m2,k1,kc,k2,omega,force,alpha=0.,beta=0.):
    """Complex displacement for real cosine force; C=alpha*M+beta*K."""
    omega,alpha,beta = map(_nn,(omega,alpha,beta))
    force = _pair(force)
    r = modes(m1,m2,k1,kc,k2)
    real,imag = [0.,0.],[0.,0.]
    for lam,p in zip(r['eigenvalues'],r['modes']):
        a = 0. if omega == sqrt(lam) else _f(lam-omega*omega)
        b = _f(omega*(alpha+beta*lam))
        mag = hypot(a,b)
        if not mag or not isfinite(mag):
            raise ValueError('Singular or unrepresentable dynamic stiffness')
        q = _f(sum(p[i]*force[i] for i in range(2))/mag)
        for i in range(2):
            real[i] = _f(real[i]+p[i]*q*(a/mag))
            imag[i] = _f(imag[i]-p[i]*q*(b/mag))
    return dict(real=real,imag=imag,amplitude=[_f(hypot(a,b)) for a,b in zip(real,imag)])
