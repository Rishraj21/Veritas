from math import expm1

import pytest
from veritas.cfd import steady_transport
from veritas.fea import axial_bar


@pytest.mark.parametrize('scheme,order', [('central',2),('upwind',1)])
@pytest.mark.parametrize('velocity', [-3,3])
def test_transport_profile_refinement(scheme,order,velocity):
    errors=[]
    for n in (40,80,160):
        result=steady_transport(1,velocity,1,0,1,[0]*n,scheme=scheme)
        errors.append(max(abs(y-expm1(velocity*x)/expm1(velocity))
                          for x,y in zip(result['centers'],result['values'])))
        assert result['max_cell_imbalance']<2e-12
    assert all(2**(order-.15)<a/b<2**(order+.15) for a,b in zip(errors,errors[1:]))


@pytest.mark.parametrize('n', [1,2,23])
def test_source_and_flux_balance(n):
    r=steady_transport(1,0,1,0,0,[2]*n,scheme='central')
    assert r['face_flux'][0]==pytest.approx(-1)
    assert r['face_flux'][-1]==pytest.approx(1)
    assert abs(r['global_imbalance']) < 1e-13


def test_large_cell_peclet():
    with pytest.raises(ValueError):
        steady_transport(1,30,0.1,0,1,[0]*10,scheme='central')
    v=steady_transport(1,30,0.1,0,1,[0]*10)['values']
    assert all(0<=x<=1 for x in v) and list(v)==sorted(v)


def test_heterogeneous_bar_series_and_energy():
    r=axial_bar([0,1,3],[200,100],[2,1],[0,0,20],{0:0.1})
    assert r['displacement']==pytest.approx([0.1,0.15,0.55])
    assert r['reactions']==pytest.approx({0:-20})
    assert r['stress']==pytest.approx([10,20])
    assert r['strain_energy']==pytest.approx(20*0.45/2)
    assert r['max_free_residual']<1e-12


def test_bar_patch_and_all_constrained():
    nodes=[0,0.2,0.7,1]
    for prescribed in [{0:0.01,3:0.03},{0:0.01,1:0.014,2:0.024,3:0.03}]:
        r=axial_bar(nodes,[200]*3,[2]*3,[0]*4,prescribed)
        assert r['displacement']==pytest.approx([0.01+0.02*x for x in nodes])
        assert r['strain']==pytest.approx([0.02]*3)
        assert sum(r['reactions'].values())==pytest.approx(0,abs=1e-12)


def test_bar_body_load_and_stress_convergence():
    errors=[]
    for n in [4,8,16]:
        nodes=[i/n for i in range(n+1)]
        r=axial_bar(nodes,[2]*n,[1]*n,[0]*(n+1),{0:0},[4]*n)
        assert r['displacement']==pytest.approx([2*x-x*x for x in nodes])
        assert r['reactions'][0]==pytest.approx(-4)
        errors.append(max(abs(s-4*(1-x)) for s,x in zip(r['stress'],nodes[:-1])))
    assert errors[0]/errors[1]==pytest.approx(2)
    assert errors[1]/errors[2]==pytest.approx(2)


@pytest.mark.parametrize('call',[
    lambda: axial_bar([0,1],[1],[1],[0,1],{}),
    lambda: axial_bar([0,0],[1],[1],[0,1],{0:0}),
    lambda: axial_bar([0,1],[1],[1],[0,1],{2:0}),
    lambda: steady_transport(1,0,1,1,2,[],scheme='central'),
])
def test_domain_rejections(call):
    with pytest.raises(ValueError): call()
