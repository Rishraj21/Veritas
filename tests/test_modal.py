import pytest
from veritas.vibrations import modal as v

def test_hand_cases():
    assert v.modes(1,1,1,2,1)['eigenvalues']==pytest.approx([1,5])
    assert v.modes(1,1,1,0,1)['eigenvalues']==[1,1]
    assert v.free_response(1,1,0,2,0,[1,1],[2,2],3)['displacement']==pytest.approx([7,7])
    assert v.harmonic_response(1,1,4,0,9,0,[8,9])['real']==pytest.approx([2,1])
    assert v.free_response(2,3,0,0,0,[1,2],[3,4],2)['displacement']==pytest.approx([7,10])
    with pytest.raises(ValueError): v.harmonic_response(1,1,4,0,9,2,[1,0])
    with pytest.raises(ValueError): v.modes(1,0,1,1,1)
    with pytest.raises(ValueError): v.modes(1,1,1,-1,1)

def test_independent_references():
    np=pytest.importorskip('numpy')
    la=pytest.importorskip('scipy.linalg')
    rng=np.random.default_rng(812)
    for _ in range(300):
        m1,m2,k1,kc,k2=map(float,10**rng.uniform(-2,2,5))
        M=np.diag([m1,m2]); K=np.array([[k1+kc,-kc],[-kc,k2+kc]])
        a=(m1,m2,k1,kc,k2); r=v.modes(*a); l,P=la.eigh(K,M); p=np.array(r['modes']).T
        assert p.T@M@p==pytest.approx(np.eye(2),abs=1e-12)
        assert np.allclose(K@p,M@p@np.diag(r['eigenvalues']),rtol=1e-9,atol=1e-9)
        assert np.allclose(r['eigenvalues'],l,rtol=1e-9,atol=1e-10)
        x,y=rng.normal(size=(2,2)); t=float(rng.uniform(0,2))
        L=np.block([[np.zeros((2,2)),np.eye(2)],[-np.linalg.solve(M,K),np.zeros((2,2))]])
        ref=la.expm(t*L)@np.r_[x,y]; z=v.free_response(*a,list(x),list(y),t)
        assert np.allclose(np.r_[z['displacement'],z['velocity']],ref,rtol=1e-9,atol=1e-10)
        w=float(rng.uniform(.1,10)); alpha,beta=.2,.01; F=rng.normal(size=2)
        ref=np.linalg.solve(K-w*w*M+1j*w*(alpha*M+beta*K),F)
        z=v.harmonic_response(*a,w,list(F),alpha,beta)
        assert np.allclose(np.array(z['real'])+1j*np.array(z['imag']),ref,rtol=1e-9,atol=1e-10)
