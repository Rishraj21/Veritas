import math
import pytest
from veritas.fluids import kinematics as k

def test_rotation():
    d=k.diagnostics([0,2,0],[[0,-2,0],[2,0,0],[0,0,0]])
    assert d["acceleration"]==[-4,0,0]
    assert d["vorticity"]==[0,0,4]
    assert d["divergence"]==0
    assert d["strain"]==[[0,0,0]]*3
    assert d["spin"]==[[0,-2,0],[2,0,0],[0,0,0]]

def test_shear_and_material():
    d=k.diagnostics([3,4,0],[[0,5,0],[0,0,0],[0,0,0]],[1,2,3])
    assert d["acceleration"]==[21,2,3]
    assert d["strain"][0][1]==2.5
    assert d["vorticity"]==[0,0,-5]
    assert k.material_derivative([1,2,3],[4,5,6],7)==39
    assert k.stream_velocity(2,3,[1,2,3,4,5])==[25,-19]

def test_circulation():
    p=[[0,0],[1,0],[1,1],[0,1]]
    f=lambda p:[-2*p[1],2*p[0]]
    assert k.circulation(p,f)==4
    assert k.circulation(p[::-1],f)==-4

def test_trace():
    f=lambda p,t:[-p[1],p[0]]
    for n in (40,80,160):
        e=k.trace(f,[1,0],0,1/n,n)[-1]
        assert e==pytest.approx([math.cos(1),math.sin(1)],abs=1/n**4)
    f=lambda p,t:[t,0]
    assert k.trace(f,[0,0],1,.1,10)[-1]==pytest.approx([1.5,0])
    assert k.trace(f,[0,0],1,.1,10,True)[-1]==pytest.approx([1,0])

def test_invalid():
    with pytest.raises(ValueError): k.diagnostics([1,2],[[0]*3]*3)
    with pytest.raises(ValueError): k.trace(lambda p,t:p,[0,0],0,0,1)
    with pytest.raises(ValueError): k.trace(lambda p,t:p,[0,0],0,1,100001)
    with pytest.raises(ValueError): k.material_derivative([1,2,float("nan")],[1,2,3])
