"""Optional NumPy reference for diagonal-mass modal analysis (SI)."""
from math import isfinite


def _array(x, shape):
    import numpy as np
    a = np.asarray(x)
    if a.shape != shape or a.dtype.kind not in "iuf":
        raise ValueError("Invalid numeric array")
    a = a.astype(float)
    if not np.isfinite(a).all():
        raise ValueError("Expected finite values")
    return a


def _nn(x):
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not isfinite(x) or x < 0:
        raise ValueError("Expected finite nonnegative number")
    return float(x)


def analyze(masses, K):
    import numpy as np
    n = len(masses)
    if not 1 <= n <= 64:
        raise ValueError("Use 1 to 64 masses")
    m = _array(masses, (n,))
    if (m <= 0).any():
        raise ValueError("Masses must be positive")
    root = np.sqrt(m)
    A = _array(K, (n,n))/root[:,None]/root[None,:]
    if not np.isfinite(A).all():
        raise ValueError("Unrepresentable normalized stiffness")
    scale = float(np.max(np.abs(A))) or 1.
    A = A/scale
    if np.max(np.abs(A-A.T)) > 1e-12:
        raise ValueError("Stiffness must be symmetric")
    A = (A+A.T)/2
    l,V = np.linalg.eigh(A)
    if l[0] < -1e-12:
        raise ValueError("Stiffness has a negative mode")
    unresolved = np.flatnonzero(np.abs(l)<=1e-12)
    l[unresolved] = 0.
    eig = l*scale
    if not np.isfinite(eig).all():
        raise ValueError("Unrepresentable eigenvalues")
    phi = V/root[:,None]
    if not np.isfinite(phi).all():
        raise ValueError("Unrepresentable modes")
    return dict(eigenvalues=eig.tolist(), omega=np.sqrt(eig).tolist(),
                modes=phi.T.tolist(), unresolved=unresolved.tolist(),
                scaled_residual=float(np.max(np.abs(A@V-V*l))),
                orthogonality_error=float(np.max(np.abs(V.T@V-np.eye(n)))))


def free_response(masses,K,x0,v0,t):
    import numpy as np
    r=analyze(masses,K); n=len(masses); t=_nn(t)
    m=np.asarray(masses,dtype=float); P=np.asarray(r["modes"]).T
    w=np.asarray(r["omega"]); z=w*t
    q=P.T@(m*_array(x0,(n,))); u=P.T@(m*_array(v0,(n,)))
    C=np.cos(z); S=t*np.sinc(z/np.pi)
    x=P@(q*C+u*S); v=P@(u*C-q*w*np.sin(z))
    if not np.isfinite(x).all() or not np.isfinite(v).all():
        raise ValueError("Unrepresentable response")
    return dict(displacement=x.tolist(),velocity=v.tolist())


def harmonic_response(masses,K,omega,force,alpha=0.,beta=0.):
    import numpy as np
    r=analyze(masses,K); n=len(masses)
    w,alpha,beta=map(_nn,(omega,alpha,beta))
    l=np.asarray(r["eigenvalues"]); P=np.asarray(r["modes"]).T
    a=l-w*w; a[w==np.asarray(r["omega"])]=0.
    d=a+1j*w*(alpha+beta*l)
    if (d==0).any() or not np.isfinite(d).all():
        raise ValueError("Singular or unrepresentable dynamic stiffness")
    x=P@((P.T@_array(force,(n,)))/d)
    if not np.isfinite(x).all() or not np.isfinite(np.abs(x)).all():
        raise ValueError("Unrepresentable response")
    return dict(real=x.real.tolist(),imag=x.imag.tolist(),amplitude=np.abs(x).tolist())
