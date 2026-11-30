import test from 'node:test';
import assert from 'node:assert/strict';
import {diagnostics,materialDerivative,streamVelocity,circulation,trace} from '../web/kinematics.mjs';
const near=(a,b,t=1e-10)=>assert.ok(Math.abs(a-b)<=t);
test('rotation and shear',()=>{
 const d=diagnostics([0,2,0],[[0,-2,0],[2,0,0],[0,0,0]]);
 assert.deepEqual(d.acceleration,[-4,0,0]);assert.deepEqual(d.vorticity,[0,0,4]);
 assert.equal(d.divergence,0);assert.deepEqual(d.strain,[[0,0,0],[0,0,0],[0,0,0]]);
 const s=diagnostics([3,4,0],[[0,5,0],[0,0,0],[0,0,0]],[1,2,3]);
 assert.deepEqual(s.acceleration,[21,2,3]);assert.equal(s.strain[0][1],2.5);
 assert.deepEqual(s.vorticity,[0,0,-5]);assert.equal(materialDerivative([1,2,3],[4,5,6],7),39);
 assert.deepEqual(streamVelocity(2,3,[1,2,3,4,5]),[25,-19]);
});
test('oriented circulation',()=>{const p=[[0,0],[1,0],[1,1],[0,1]],f=([x,y])=>[-2*y,2*x];assert.equal(circulation(p,f),4);assert.equal(circulation(p.reverse(),f),-4);});
test('trace',()=>{for(const n of [40,80,160]){const e=trace(([x,y])=>[-y,x],[1,0],0,1/n,n).at(-1);near(e[0],Math.cos(1),1/n**4);near(e[1],Math.sin(1),1/n**4);}near(trace((p,t)=>[t,0],[0,0],1,.1,10).at(-1)[0],1.5);near(trace((p,t)=>[t,0],[0,0],1,.1,10,true).at(-1)[0],1);});
test('invalid',()=>{assert.throws(()=>diagnostics([1,2],[[0,0,0],[0,0,0],[0,0,0]]));assert.throws(()=>trace(p=>p,[0,0],0,0,1));assert.throws(()=>trace(p=>p,[0,0],0,1,100001));assert.throws(()=>materialDerivative([1,2,NaN],[1,2,3]));});
