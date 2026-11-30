import test from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';import {staticsModels,pressure_path,polyline_load} from '../web/statics.mjs';
const models=new Map(staticsModels.map(m=>[m[0],m[5]]));
const cases=JSON.parse(readFileSync(new URL('./statics_cases.json',import.meta.url),'utf8'));
for(const [id,args,e] of cases)test(id,()=>assert(Math.abs(models.get(id)(...args)-e)<=1e-12+Math.abs(e)*1e-10));
test('paths',()=>{const a=pressure_path([[1000,-2],[800,1]],101325,10);assert.deepEqual(a,{delta:12000,pressure:113325});assert.equal(pressure_path([[800,-1],[1000,2]],a.pressure,10).pressure,101325);assert.equal(pressure_path([[1,-1e16],[1,-1],[1,1e16]],0,1).delta,1);function* stream(){for(let i=0;i<100000;i++)yield [1000,0];}assert.equal(pressure_path(stream()).delta,0);});
test('invalid',()=>{for(const [id,args] of [['gas_pressure',[1,2,287,1,-1,9.81]],['liquid_pressure_change',[1,1,1,1]],['pressure_offset',[0,1]],['floating_fraction',[1100,1000]],['plane_moment',[1,1,2,9.81]],['rotation_level_change',[1,-1,2,9.81]]])assert.throws(()=>models.get(id)(...args));assert.throws(()=>pressure_path([[0,1]]));});
test('defaults',()=>{for(const m of staticsModels)assert(Number.isFinite(m[5](...m[4].map(v=>v[2]))));});

test('extended invalid',()=>{for(const [id,args] of [['partial_gate_center',[1000,2,3,-4,10]],['quarter_arc_horizontal',[1000,3,2,-1,10]],['layered_buoyancy',[800,-1,1000,1,10]],['layered_buoyancy_center',[800,0,2,1000,0,0]],['rotating_tank_rim',[1,1,2,1,10]],['translating_tank_retained',[1,1,1,1,1,0]]])assert.throws(()=>models.get(id)(...args));});
test('tank closure',()=>{for(const mean of [0,.01,.5,1,2])for(const w of [0,1,3,10]){const args=[1,2,mean,w,1];assert(Math.abs(models.get('rotating_tank_retained')(...args)+models.get('rotating_tank_spill')(...args)-Math.PI*mean)<1e-12);assert(models.get('rotating_tank_dry_radius')(...args)<=1);}});

const geometryCases=JSON.parse(readFileSync(new URL('./statics_geometry_cases.json',import.meta.url),'utf8'));
for(const {points,expected} of geometryCases)test('polyline reference',()=>{function* stream(){yield* points;}const r=polyline_load(stream(),1000,2,10);[r.fx,r.fz,r.moment].forEach((v,i)=>assert(Math.abs(v-expected[i])<=1e-8+Math.abs(expected[i])*1e-10));});
test('invalid geometry',()=>{assert.throws(()=>polyline_load([],1000,2));assert.throws(()=>polyline_load([[1,2]],1000,2));assert.throws(()=>polyline_load([[0,0],[1,NaN]],1000,2));assert.throws(()=>polyline_load([[0,0,1],[1,2]],1000,2));assert.throws(()=>models.get('prism_buoyancy_center')(2,1,3,1,800,1000));assert.throws(()=>models.get('prism_buoyancy')(2,-3,1,1,1000,800,10));});

// Keep the existing CI command compatible while including FM03 cases.
import './kinematics.test.mjs';

import './balances.test.mjs';

import './inviscid.test.mjs';
