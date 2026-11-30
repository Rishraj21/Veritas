import json
from pathlib import Path
import pytest
from veritas.fluids.balances import port_balance, mechanical_head, required_shaft_power
c=json.loads(Path(__file__).with_name('balances_cases.json').read_text())
def test_reference():
    for k,v in c['expected'].items(): assert port_balance(c['ports'])[k]==pytest.approx(v)
    assert mechanical_head(*c['head'][0])==pytest.approx(c['head'][1])
    assert required_shaft_power(*c['power'][0])==pytest.approx(c['power'][1])
def test_invalid():
    for fn in (lambda:port_balance([]),lambda:port_balance([[1,[0,0,0],[1,0,0],0,[0,0,0]]]),lambda:mechanical_head(0,1,-1,0),lambda:required_shaft_power(1,1,0,1,-1)):
        with pytest.raises(ValueError): fn()
