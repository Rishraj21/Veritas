from math import sqrt

import pytest

from veritas.mechanics import (composite_rectangles, particle_motion, pin_roller,
                               resultant, static_contact, truss)


def triangle():
    return dict(joints=[[0,0],[4,0],[2,3]],members=[[0,1],[0,2],[1,2]],
                supports=[[0,1,0],[0,0,1],[1,0,1]],loads=[[0,0],[0,0],[0,-1200]])


def test_truss_by_hand_and_independent_nodal_balance():
    data=triangle()
    r=truss(**data)
    assert r['member_forces'] == pytest.approx([400,-200*sqrt(13),-200*sqrt(13)])
    assert r['reactions'] == pytest.approx([0,600,600],abs=1e-10)
    assert r['max_joint_residual'] < 1e-10
    data['members']=[(j,i) for i,j in data['members']]
    data['joints']=[(-y+12345,x-6789) for x,y in data['joints']]
    data['loads']=[(-y,x) for x,y in data['loads']]
    data['supports']=[(i,-y,x) for i,x,y in data['supports']]
    rotated=truss(**data)
    assert rotated['member_forces'] == pytest.approx(r['member_forces'])
    assert rotated['reactions'] == pytest.approx(r['reactions'],abs=1e-10)


def test_mechanism_and_bad_topology():
    data=triangle()
    for changes in [dict(joints=[[0,0],[2,0],[4,0]]), dict(members=[[0,1],[1,0],[2,0]]),
                    dict(members=[[0,3],[0,2],[1,2]]), dict(supports=[[0,1,0]]),
                    dict(supports=[[0,1,0],[0,1,0],[2,0,1]])]:
        with pytest.raises(ValueError):
            truss(**(data | changes))


def test_pin_and_roller_balance_under_eccentric_force_and_couple():
    loads=[(2,1,5,-30)]
    answer=pin_roller(loads,[0,0],[4,0],[0,2],couples=[5])
    assert answer['pin_force'] == (-5,15) and answer['roller_force'] == (0,15)
    all_loads=loads+[(0,0,*answer['pin_force']),(4,0,*answer['roller_force'])]
    assert resultant(all_loads,[5],[12,-4]) == {'force':(0,0),'moment':0}
    with pytest.raises(ValueError):
        pin_roller(loads,[0,0],[2,0],[1,0])


def test_composite_tube_and_translation():
    def tube(x,y):
        return composite_rectangles([(x,y,4,6,1),(x,y,2,4,-1)])
    for x,y in [(0,0),(1e9,-1e9)]:
        r=tube(x,y)
        assert r['area']==16 and r['centroid']==(x,y)
        assert r['ix']==pytest.approx((4*6**3-2*4**3)/12)
        assert r['iy']==pytest.approx((6*4**3-4*2**3)/12)
        assert r['ixy']==0
    s=composite_rectangles([(0,0,1,1,1),(2,2,1,1,1)])
    assert s['ixy']==2
    with pytest.raises(ValueError):
        composite_rectangles([(0,0,1,1,-1)])


def test_static_friction_limit_and_motion_work():
    assert static_contact(-4,10,0.4)==dict(required_friction=4,limit=4,margin=0,can_stick=True)
    assert not static_contact(4.01,10,0.4)['can_stick']
    r=particle_motion(2,[1,2],[4,-1],[-1,2],3)
    assert r['position']==(8.5,8) and r['velocity']==(1,5) and r['impulse']==(-6,12)
    assert r['work']==(1**2+5**2)-(4**2+(-1)**2)
    assert particle_motion(1,[1,2],[3,4],[0,0],0)['work']==0
