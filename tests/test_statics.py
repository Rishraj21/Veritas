import json
from pathlib import Path
import pytest
from veritas.fluids import statics as s

@pytest.mark.parametrize('name,args,expected',json.loads(Path(__file__).with_name('statics_cases.json').read_text()))
def test_cases(name,args,expected):
    assert getattr(s,name)(*args)==pytest.approx(expected,rel=1e-10,abs=1e-12)


def test_paths():
    a=s.pressure_path(iter([(1000,-2),(800,1)]),101325,10)
    assert a.delta==12000 and a.pressure==113325
    assert s.pressure_path([(800,-1),(1000,2)],a.pressure,10).pressure==101325
    assert s.pressure_path([(1,-1e16),(1,-1),(1,1e16)],0,1).delta==1
    assert s.pressure_path(((1000,0) for _ in range(100000))).delta==0


@pytest.mark.parametrize('call',[lambda:s.gas_pressure(1,2,287,1,-1),lambda:s.liquid_pressure_change(1,1,1,1),lambda:s.pressure_offset(0,1),lambda:s.floating_fraction(1100,1000),lambda:s.plane_moment(1,1,2),lambda:s.rotation_level_change(1,-1,2),lambda:s.pressure_path([(0,1)])])
def test_invalid(call):
    with pytest.raises(ValueError): call()

@pytest.mark.parametrize('call', [
    lambda:s.partial_gate_center(1000,2,3,-4),
    lambda:s.quarter_arc_horizontal(1000,3,2,-1),
    lambda:s.layered_buoyancy(800,-1,1000,1),
    lambda:s.layered_buoyancy_center(800,0,2,1000,0,0),
    lambda:s.rotating_tank_rim(1,1,2,1),
    lambda:s.translating_tank_retained(1,1,1,1,1,0),
])
def test_extended_invalid(call):
    with pytest.raises(ValueError): call()


def test_tank_volume_closure():
    from math import pi
    for mean in (0,.01,.5,1,2):
        for w in (0,1,3,10):
            args=(1,2,mean,w,1)
            assert s.rotating_tank_retained(*args)+s.rotating_tank_spill(*args)==pytest.approx(pi*mean)
            assert 0<=s.rotating_tank_rim(*args)<=2
            assert 0<=s.rotating_tank_dry_radius(*args)<=1


@pytest.mark.parametrize('case',json.loads(Path(__file__).with_name('statics_geometry_cases.json').read_text()))
def test_polyline(case):
    result=s.polyline_load(iter(case['points']),1000,2,10)
    assert (result.fx,result.fz,result.moment)==pytest.approx(case['expected'],rel=1e-10,abs=1e-8)


def test_geometry_invalid():
    for call in (lambda:s.polyline_load([],1000,2), lambda:s.polyline_load([(1,2)],1000,2),
                 lambda:s.polyline_load([(0,0),(1,float('nan'))],1000,2),
                 lambda:s.prism_buoyancy_center(2,1,3,1,800,1000),
                 lambda:s.prism_buoyancy(2,-3,1,1,1000,800)):
        with pytest.raises(ValueError): call()
