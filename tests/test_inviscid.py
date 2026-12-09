import json
from pathlib import Path
from math import pi,cos,sin
import pytest
from veritas.fluids import inviscid as m
c=json.loads(Path(__file__).with_name('inviscid_cases.json').read_text())
@pytest.mark.parametrize('name,args,expected',c['scalar'])
def test_scalar(name,args,expected):
    assert getattr(m,name)(*args)==pytest.approx(expected)
@pytest.mark.parametrize('case',c['fields'])
def test_fields(case):
    assert m.potential_flow(*case['args'])==pytest.approx(case['expected'])
@pytest.mark.parametrize('case',c['cylinders'])
def test_cylinder(case):
    assert m.cylinder_flow(*case['args'])==pytest.approx(case['expected'])
def test_cylinder_load():
    # Uniform angle midpoint quadrature; pressure perturbation only.
    n=128; a=2; U=3; G=5; rho=1000
    fx=fy=0
    for i in range(n):
        t=(i+.5)*2*pi/n
        x,y=a*cos(t),a*sin(t)
        # Evaluate analytical boundary at a slightly exterior radius to avoid roundoff.
        v=m.cylinder_flow(x*(1+1e-14),y*(1+1e-14),a,U,G)
        dp=.5*rho*U*U*v['cp']
        fx-=dp*a*cos(t)*2*pi/n
        fy-=dp*a*sin(t)*2*pi/n
        assert abs(v['u']*cos(t)+v['v']*sin(t))<1e-11
    assert fx==pytest.approx(0,abs=1e-8)
    assert fy==pytest.approx(-rho*U*G)
def test_invalid():
    for fn in [lambda:m.bernoulli_pressure(0,0,1,0,2,0),lambda:m.torricelli_speed(-1),lambda:m.potential_flow(0,0,[0,0],[['source',0,0,1]]),lambda:m.cylinder_flow(0,0,1,1),lambda:m.potential_flow(1,0,[0,0],[['bad',0,0,1]])]:
        with pytest.raises(ValueError):fn()
