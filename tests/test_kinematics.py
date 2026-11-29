import json
from pathlib import Path
from math import cos,sin,dist
import pytest
from veritas.fluids import kinematics as k

cases=json.loads(Path(__file__).with_name('kinematics_cases.json').read_text())

@pytest.mark.parametrize('c',cases['diagnostics'])
def test_diagnostics(c):
    r=k.diagnostics(c['u'],c['J'],c['local'])
    for key,value in c['expected'].items():
        assert r[key]==pytest.approx(value)

@pytest.mark.parametrize('c',cases['traces'])
def test_trace(c):
    f=k.affine_field(c['offset'],c['J'],c['local'])
    r=k.trace(f,c['seed'],c['time'],c['step'],c['steps'],frozen=c['frozen'])
    assert len(r)==3*(c['steps']+1)
    assert dist(r[-3:],c['expected'])<=c['tol']

def test_other():
    c=cases['circulation']
    assert k.circulation(c['points'],c['velocities'])==c['expected']
    assert k.circulation(c['points'][::-1],c['velocities'][::-1])==-c['expected']
    assert k.material_derivative([2,-1,3],[1,2,3],4)==13
    r=k.streamfunction_2d(2,3,[0,0,0,-.5,0,-.5])
    assert r['psi']==-6.5
    assert r['velocity']==(-3,2,0)
    assert k.diagnostics(r['velocity'],r['gradient'])['vorticity']==(0,0,2)

def test_convergence():
    c=cases['traces'][0]
    f=k.affine_field(c['offset'],c['J'])
    errors=[dist(k.trace(f,[1,0,0],0,1/n,n)[-3:],[cos(1),sin(1),0]) for n in [10,20,40]]
    assert all(15<errors[i]/errors[i+1]<17 for i in (0,1))

def test_invalid():
    for fn in [lambda:k.diagnostics([1,2],[0]*9),lambda:k.diagnostics([1,2,3],[float('nan')]*9),
               lambda:k.trace(lambda x,t:x,[0,0,0],0,0,5),lambda:k.trace(lambda x,t:x,[0,0,0],0,1,100001),
               lambda:k.trace(lambda x,t:[1,2],[0,0,0],0,1,1),lambda:k.circulation([],[])]:
        with pytest.raises(ValueError): fn()
