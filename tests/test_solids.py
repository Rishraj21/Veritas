from math import pi, sqrt

import pytest

from veritas.solids import bending_stress, euler_buckling, plane_stress, simply_supported_beam


def test_midspan_and_uniform_reference():
    p,l,e,i=1000,4,200e9,1e-5
    r=simply_supported_beam(l,e,i,[(2,p)],[],[0,2,4])
    assert (r['left_reaction'],r['right_reaction'])==(500,500)
    left,mid,right=r['stations']
    assert mid['deflection']==pytest.approx(-p*l**3/(48*e*i))
    assert (mid['moment'],mid['shear'],mid['slope'])==(p*l/4,-p/2,0)
    assert left['deflection']==right['deflection']==right['shear']==0
    w=300
    mid=simply_supported_beam(l,e,i,[],[(0,l,w)],[l/2])['stations'][0]
    assert mid['deflection']==pytest.approx(-5*w*l**4/(384*e*i))
    assert mid['moment']==w*l*l/8


def test_partial_udl_matches_numerically_integrated_point_loads():
    a,b,w=1.3,2.9,-350
    points=[(a+(k+0.5)*(b-a)/500,w*(b-a)/500) for k in range(500)]
    sample=[0,0.7,a,2,b,3.3,4]
    ref=simply_supported_beam(4,2e11,1e-5,points,[],sample)
    out=simply_supported_beam(4,2e11,1e-5,[],[(a,b,w)],sample)
    for x,y in zip(ref['stations'],out['stations']):
        assert x['deflection']==pytest.approx(y['deflection'],rel=2e-6,abs=1e-14)
    assert abs(out['stations'][-1]['moment'])<1e-12


def test_stress_rotation_and_invariants():
    pure=plane_stress(0,0,50,pi/4)
    assert pure['sigma_x_rotated']==pytest.approx(50)
    assert abs(pure['tau_rotated'])<1e-12
    assert pure['von_mises']==pytest.approx(sqrt(3)*50)
    a=plane_stress(4,-2,3,0.43)
    b=plane_stress(a['sigma_x_rotated'],a['sigma_y_rotated'],a['tau_rotated'])
    assert a['von_mises']==pytest.approx(b['von_mises'])
    assert bending_stress(100,0.01,1e-5)==pytest.approx(-1e5)
    assert euler_buckling(200e9,1e-6,2,2)==pytest.approx(pi*pi*200e3/16)


def test_invalid_beam_domains():
    with pytest.raises(ValueError):
        simply_supported_beam(2,1,1,[],[(1,0,3)],[0])
    with pytest.raises(ValueError):
        simply_supported_beam(2,1,1,[(3,1)],[],[0])
