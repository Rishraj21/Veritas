import test from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';import {calculate,catalog} from '../web/fluids.mjs';
const cases=JSON.parse(readFileSync(new URL('./fluid_cases.json',import.meta.url),'utf8'));
for(const [id,args,expected] of cases)test(id,()=>assert(Math.abs(calculate(id,args)-expected)<=1e-15+Math.abs(expected)*1e-12));
test('invalid',()=>{for(const [id,args] of [['density',[1,0]],['shear_stress',[-1,2]],['capillary_rise',[.07,4,.001,1000,9.81]],['hydrostatic_pressure',[1000,-1,0,9.81]],['density',[NaN,1]],['density',[true,1]]])assert.throws(()=>calculate(id,args));});
test('catalog defaults',()=>{for(const m of catalog)assert(Number.isFinite(calculate(m.id,m.fields.map(f=>f[2]))));});

import {buckinghamPi} from '../web/similarity.mjs';
const similarity = JSON.parse(readFileSync(new URL('./similarity_cases.json', import.meta.url)));
for (const [id, args, expected] of similarity.groups) {
  test(`${id} with ${args}`, () => {
    assert.ok(Math.abs(calculate(id, args) - expected) <= 1e-12 * Math.abs(expected));
  });
}
test('similarity domains', () => {
  for (const [id, args] of similarity.invalid) assert.throws(() => calculate(id, args));
});
test('exact Buckingham Pi bases', () => {
  for (const [matrix, rank, basis] of similarity.pi) {
    assert.deepEqual(buckinghamPi(matrix), {rank, basis: basis.map(v => v.map(BigInt))});
  }
});
test('invalid dimension matrices', () => {
  for (const matrix of [[], [[]], [[2], [1, 2]], [[0.5]], [[true]], [[65]], Array(8).fill([1])])
    assert.throws(() => buckinghamPi(matrix));
});

import './flow-lab.test.mjs';

import {thermalModels,evaluateThermal} from '../web/thermal.mjs';
test('thermal defaults and gas first law',()=>{
  for (const m of thermalModels) assert.equal(evaluateThermal(m.id,m.fields.map(field=>field[1])).length,m.outputs.length);
  for (const n of [1,1.000000000001,1.4]) {
    const [p,t,w,du,q]=evaluateThermal('polytropic',[1e5,300,2,n,1004.5,287]);
    assert.ok(Math.abs(q-du-w)<1e-9 && Math.abs(t/300-2*p/1e5)<1e-12);
    if(n===1) assert.ok(Math.abs(w-287*300*Math.log(2))<1e-9);
    if(n===1.4) assert.ok(Math.abs(q)<1e-9);
  }
  const cycle=evaluateThermal('brayton',[300,1400,8,1004.5,287,1,1]);
  assert.ok(Math.abs(cycle[7]-(1-8**(-2/7)))<1e-12);
});
test('thermal exchanger energy balances, pinch and area',()=>{
  for (const mode of ['parallel','counterflow']) {
    const [q,h,c]=evaluateThermal('rating_'+mode,[400,300,1000,1000,1300]);
    assert.ok(Math.abs(q-1000*(400-h))<1e-8 && Math.abs(q-1000*(c-300))<1e-8);
    const [area]=evaluateThermal('area_'+mode,[q,650,400,h,300,c]);
    assert.ok(Math.abs(area-2)<1e-12);
  }
  assert.throws(()=>evaluateThermal('area_parallel',[1000,500,350,310,300,320]));
});
