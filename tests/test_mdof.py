import pytest
from veritas.vibrations import mdof as v
np=pytest.importorskip("numpy")


def test_chain_and_rigid():
    assert v.analyze([1,1,1],[[2,-1,0],[-1,2,-1],[0,-1,2]])["eigenvalues"]==pytest.approx([2-2**.5,2,2+2**.5])
    assert v.free_response([1,1],[[1,-1],[-1,1]],[1,1],[2,2],3)["displacement"]==pytest.approx([7,7])
    with pytest.raises(ValueError): v.analyze([1,0],[[1,0],[0,1]])
    with pytest.raises(ValueError): v.analyze([1,1],[[1,1],[0,1]])
    with pytest.raises(ValueError): v.analyze([1,1],[[1,0],[0,-1]])
    with pytest.raises(ValueError): v.harmonic_response([1],[[4]],2,[1])


def test_references():
    la=pytest.importorskip("scipy.linalg")
    rng=np.random.default_rng(52)
    for t in range(60):
        n=2+t%15; m=rng.uniform(.5,5.5,n); M=np.diag(m)
        Q,_=np.linalg.qr(rng.normal(size=(n,n)))
        l=np.sort(rng.uniform(.1,20,n)); K=np.sqrt(m[:,None]*m[None,:])*((Q*l)@Q.T)
        r=v.analyze(m,K)
        assert np.allclose(r["eigenvalues"],l,rtol=1e-9,atol=1e-10)
        x,y=rng.normal(size=(2,n)); dt=.7
        L=np.block([[np.zeros((n,n)),np.eye(n)],[-np.linalg.solve(M,K),np.zeros((n,n))]])
        ref=la.expm(dt*L)@np.r_[x,y]; z=v.free_response(m,K,x,y,dt)
        assert np.allclose(np.r_[z["displacement"],z["velocity"]],ref,rtol=1e-9,atol=1e-10)
        w,a,b=2,.2,.01; F=rng.normal(size=n)
        ref=np.linalg.solve(K-w*w*M+1j*w*(a*M+b*K),F); z=v.harmonic_response(m,K,w,F,a,b)
        assert np.allclose(np.array(z["real"])+1j*np.array(z["imag"]),ref,rtol=1e-9,atol=1e-10)
