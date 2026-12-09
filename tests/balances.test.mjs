import test from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';import * as b from '../web/balances.mjs';
const c=JSON.parse(readFileSync(new URL('./balances_cases.json',import.meta.url)));
test('control volume reference',()=>{assert.deepEqual(b.port_balance(c.ports),c.expected);assert(Math.abs(b.mechanical_head(...c.head[0])-c.head[1])<1e-12);assert(Math.abs(b.required_shaft_power(...c.power[0])-c.power[1])<1e-10);});
test('invalid balance',()=>{assert.throws(()=>b.port_balance([]));assert.throws(()=>b.mechanical_head(0,1,-1,0));assert.throws(()=>b.required_shaft_power(1,1,0,1,-1));});

test('reaction and supplied storage',()=>{const ports=[[1000,[-.1,0,0],[2,0,0],10000,[0,0,0]],[1000,[0,.05,0],[0,4,0],0,[1,0,0]]];const r=b.control_volume_reaction(ports,2,[10,20,30],[0,0,40],[0,0,-100],[0,0,50]);assert.equal(r.mass_residual,2);assert.deepEqual(r.wall_force,[-1390,820,130]);assert.deepEqual(r.wall_moment,[0,0,790]);assert.deepEqual(r.fluid_on_wall_force,[1390,-820,-130]);assert.deepEqual(r.fluid_on_wall_moment,[0,0,-790]);});
