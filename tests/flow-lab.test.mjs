import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {evaluateFlow, flowModels} from '../web/flow-lab.mjs';

const cases=JSON.parse(readFileSync(new URL('./flow_lab_cases.json',import.meta.url)));
for (const [id,args,expected] of cases) test('flow lab reference: '+id, () => {
  const actual=evaluateFlow(id,args);
  assert.equal(actual.length,expected.length);
  expected.forEach((value,i) => assert.ok(Math.abs(actual[i]-value) <= 1e-14+2e-11*Math.abs(value)));
});
test('every model default returns all labeled outputs', () => {
  assert.equal(new Set(flowModels.map(m=>m.id)).size, flowModels.length);
  for (const m of flowModels) assert.equal(evaluateFlow(m.id,m.fields.map(f=>f[1])).length,m.outputs.length);
});
test('both Mach branches and normal depth satisfy governing equations', () => {
  for (const branch of ['subsonic','supersonic']) {
    const [m,residual]=evaluateFlow('area_mach_'+branch,[1.6875,1.4]);
    assert.ok(branch==='subsonic'?m<1:m>1);
    assert.ok(Math.abs((5/6*(1+m*m/5))**3/m-1.6875)<1e-11 && residual<1e-11);
  }
  const [y,residual]=evaluateFlow('normal_depth',[16,4,0.01,0.05,5]);
  assert.ok(Math.abs(y-2)<1e-10 && residual<1e-11);
  const [f]=evaluateFlow('darcy_factor',[1e5,0.001]);
  assert.ok(Math.abs(1/Math.sqrt(f)+2*Math.log10(0.001/3.7+2.51/1e5/Math.sqrt(f)))<3e-12);
});
test('invalid physical regimes and input types', () => {
  for (const [id,args] of [
    ['darcy_factor',[3000,0]],['pitot_speed',[false,1]],['stokes_settling',[5000,1000,1,0.001,10]],
    ['rectangular_weir',[1,-1,0.6,10]],['normal_shock',[0.8,1.4]],['uncertainty_pair',[1,2,3,4,1.1]],
    ['gradually_varied_slope',[1,1,1,0.002,0.03,1]]]) assert.throws(()=>evaluateFlow(id,args));
});
