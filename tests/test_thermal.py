import pytest

from veritas.heat import exchanger_area, exchanger_rating, log_mean_difference
from veritas.thermo import brayton, polytropic


@pytest.mark.parametrize("n", [0, 1, 1-1e-12, 1+1e-12, 1.4, 2.1])
@pytest.mark.parametrize("v", [0.6,1,2])
def test_polytropic_work_by_quadrature(n,v):
    t,r,cp=300,287,1004.5
    state=polytropic(1e5,t,v,n,cp,r)
    # Integrate p dv in normalized volume by composite Simpson quadrature.
    steps=400
    summation=0
    for i in range(steps+1):
        x=1+(v-1)*i/steps
        summation+=(1 if i in (0,steps) else 4 if i%2 else 2)*x**(-n)
    w=r*t*(v-1)*summation/(3*steps)
    assert state["work_out"]==pytest.approx(w,rel=2e-10,abs=1e-11)
    assert state["temperature"]==pytest.approx(t*v**(1-n))
    assert state["heat_in"]-state["work_out"]==pytest.approx(state["internal_energy_change"],abs=1e-10)
    assert state["pressure"]*v/1e5==pytest.approx(state["temperature"]/t)
    if n==1.4:
        assert abs(state["heat_in"])<1e-9


def test_brayton_loss_and_energy_balance():
    ideal=brayton(300,1400,8,1004.5,287)
    actual=brayton(300,1400,8,1004.5,287,0.85,0.9)
    assert ideal["efficiency"]==pytest.approx(1-8**(-2/7))
    assert 0<actual["efficiency"]<ideal["efficiency"]
    assert actual["net_work"]==pytest.approx(actual["heat_in"]-actual["heat_rejected"])
    assert actual["turbine_work"]-actual["compressor_work"]==pytest.approx(actual["net_work"])


@pytest.mark.parametrize("arrangement", ["parallel","counterflow"])
@pytest.mark.parametrize("ch,cc", [(1000,1000),(1000,1000.0000001),(600,1700),(1700,600)])
def test_rating_and_sizing_are_inverse(arrangement,ch,cc):
    ua=1300
    result=exchanger_rating(420,300,ch,cc,ua,arrangement)
    q=result['heat_rate']
    assert ch*(420-result['hot_out'])==pytest.approx(q)
    assert cc*(result['cold_out']-300)==pytest.approx(q)
    design=exchanger_area(q,650,420,result['hot_out'],300,result['cold_out'],arrangement)
    assert design['area']==pytest.approx(2)
    if arrangement=='parallel':
        assert result['hot_out']>=result['cold_out']


def test_limits_and_known_solution():
    r=exchanger_rating(400,300,1000,1000,1000,"counterflow")
    assert r['effectiveness']==0.5 and r['hot_out']==r['cold_out']==350
    assert log_mean_difference(50,50)==50
    assert log_mean_difference(50,50+1e-10)==pytest.approx(50+5e-11,abs=1e-13)
    assert exchanger_rating(400,300,1000,2000,0,"parallel")['heat_rate']==0
    assert exchanger_rating(300,300,1000,2000,1000,"counterflow")['heat_rate']==0


@pytest.mark.parametrize('call',[
    lambda: polytropic(1e5,300,1,-1,250,287),lambda: brayton(300,350,10,1004.5,287),
    lambda: brayton(300,1400,8,1004.5,287,1.1),lambda: log_mean_difference(2,0),
    lambda: exchanger_area(1000,500,350,310,300,320,'parallel'),
    lambda: exchanger_area(0,500,350,340,300,310,'counterflow'),
    lambda: exchanger_area(1000,500,350,350,300,310,'counterflow'),
    lambda: exchanger_rating(300,400,1000,1000,100,'counterflow'),
    lambda: exchanger_rating(400,300,1000,1000,100,'crossflow')])
def test_invalid(call):
    with pytest.raises(ValueError):
        call()
