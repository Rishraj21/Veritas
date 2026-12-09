import json
from pathlib import Path
from math import sqrt
import pytest
from veritas import vibrations as v

@pytest.mark.parametrize("name,args,expected",json.loads(Path(__file__).with_name("vibration_cases.json").read_text()))
def test_shared(name,args,expected):
    result=getattr(v,name)(*args)
    for key,value in expected.items():
        if value is None:
            assert result[key] is None
        else:
            assert result[key]==pytest.approx(value,abs=1e-12)

@pytest.mark.parametrize("c",[0,0.4,3.99999999,4,4.00000001,10,400])
def test_energy_and_semigroup(c):
    m,k=1,4
    a=v.free_response(m,c,k,.2,-.4,.3)
    b=v.free_response(m,c,k,a["displacement"],a["velocity"],.7)
    d=v.free_response(m,c,k,.2,-.4,1)
    assert b==pytest.approx(d,abs=1e-12)
    energy=lambda r: .5*(m*r["velocity"]**2+k*r["displacement"]**2)
    assert energy(d)<=energy(a)+1e-13
    if c==0:
        assert energy(d)==pytest.approx(energy(a))

def test_isolation_and_invalid():
    for c in [0,4,20]:
        assert v.harmonic_response(2,c,50,5*sqrt(2),1)["force_transmissibility"]==pytest.approx(1)
    for fn in [lambda:v.free_response(0,1,1,0,0,0),lambda:v.free_response(1,-1,1,0,0,0),
               lambda:v.free_response(1,1,1,0,0,-1),lambda:v.harmonic_response(1,0,4,2,1),
               lambda:v.logarithmic_decrement(1,2),lambda:v.logarithmic_decrement(1,1,0)]:
        with pytest.raises(ValueError):fn()

def test_independent_matrix_exponential():
    np=pytest.importorskip("numpy")
    la=pytest.importorskip("scipy.linalg")
    rng=np.random.default_rng(42)
    for z in [0,.01,.2,.999999999,1,1.000000001,2,10,100]:
        for _ in range(30):
            m=float(rng.uniform(.5,10)); w=float(rng.uniform(.2,20)); k=m*w*w
            c=2*m*w*z; x,y=map(float,rng.normal(size=2)); t=float(rng.uniform(0,10)/w)
            ref=la.expm(np.array([[0,1],[-k/m,-c/m]])*t)@np.array([x,y])
            actual=v.free_response(m,c,k,x,y,t)
            assert [actual["displacement"],actual["velocity"]]==pytest.approx(ref,rel=1e-10,abs=1e-11)
