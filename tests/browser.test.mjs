import test from 'node:test';import assert from 'node:assert/strict';import {poisson,cg,multigrid,csr,solve,tensor3,fileNorm} from '../web/numerics.mjs';import {wasmPoisson} from '../web/wasm.mjs';
test('multigrid against CG and convergence',()=>{for(const n of [7,31,63]){const b=new Float64Array(n*n).fill(1),a=cg(poisson(n,n),b,{rtol:1e-10}),m=multigrid(n,b,{rtol:1e-10});assert(a.converged&&m.converged);assert(m.iterations<=15);assert(Math.max(...m.x.map((v,i)=>Math.abs(v-a.x[i])))<1e-6);}});
test('CSR breakdown and fallback budget',()=>{const a=csr(2,new Uint32Array([0,1,2]),new Uint32Array([1,0]),new Float64Array([1,1]));const r=solve(a,[1,0]);assert(r.converged);assert.equal(r.method,'bicgstab → gmres');assert.deepEqual([...r.x],[0,1]);assert(!solve(a,[1,0],{budget:112}).converged);});
test('nonsymmetric CSR',()=>{const a=csr(3,new Uint32Array([0,2,4,6]),new Uint32Array([0,1,1,2,0,2]),new Float64Array([4,1,3,-1,2,5]));const r=solve(a,[5,2,7]);assert(r.converged);assert(r.x.every(v=>Math.abs(v-1)<1e-8));});
test('WASM stencil agrees exactly on rectangular grids',async()=>{for(const [nx,ny] of [[1,1],[1,7],[9,4],[16,16]]){const a=poisson(nx,ny),w=await wasmPoisson(nx,ny),x=Float64Array.from({length:a.n},(_,i)=>Math.sin(i)),y=new Float64Array(a.n),z=y.slice();a.apply(x,y);w.apply(x,z);assert.deepEqual(y,z);}});
test('tensor contraction agrees with direct Kronecker sum',()=>{const n=3,m=2,B=[1,2,3,4,5,6],x=Array.from({length:n**3},(_,i)=>i/7),y=tensor3(B,n,m,x);for(let i=0;i<m;i++)for(let j=0;j<m;j++)for(let k=0;k<m;k++){let s=0;for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++)s+=B[i*n+a]*B[j*n+b]*B[k*n+c]*x[(a*n+b)*n+c];assert(Math.abs(y[(i*m+j)*m+k]-s)<1e-10);}});
test('chunk streaming and validation',async()=>{const b=new ArrayBuffer(24),v=new DataView(b);[3,4,12].forEach((x,i)=>v.setFloat64(i*8,x,true));assert.equal((await fileNorm(new Blob([b]),{chunkBytes:8})).norm,13);await assert.rejects(()=>fileNorm(new Blob(['a'])));assert.throws(()=>multigrid(8,new Float64Array(64)));assert.throws(()=>cg(poisson(100,100),new Float64Array(10000),{budget:100}));});

import {truss} from '../web/truss.mjs';
test('planar joint forces, inclined members and mechanism rejection', () => {
  const model = {joints:[[0,0],[4,0],[2,3]],members:[[0,1],[0,2],[1,2]],
    supports:[[0,1,0],[0,0,1],[1,0,1]],loads:[[0,0],[0,0],[0,-1200]]};
  const r = truss(model);
  [400,-200*Math.sqrt(13),-200*Math.sqrt(13)].forEach((v,i)=>assert.ok(Math.abs(r.member_forces[i]-v)<1e-10));
  assert.ok(r.max_joint_residual<1e-10);
  assert.throws(()=>truss({...model,joints:[[0,0],[4,0],[8,0]]}));
  assert.throws(()=>truss({...model,members:[[0,1],[1,0],[1,2]]}));
});

import {beam} from '../web/beam.mjs';
test('simply supported beam and split uniform load', () => {
  const model={length:4,modulus:200e9,inertia:1e-5,points:[[2,1000]],segments:[]};
  const r=beam(model,[0,2,4]);
  assert.deepEqual([r.left,r.right],[500,500]);
  assert.equal(r.stations[1].moment,1000);
  assert.ok(Math.abs(r.stations[1].deflection+1000*64/(48*2e6))<1e-15);
  const a=beam({...model,points:[],segments:[[0,2,300],[2,4,300]]},[2]);
  assert.ok(Math.abs(a.stations[0].deflection+5*300*4**4/(384*2e6))<1e-15);
  assert.throws(()=>beam(model,[-1]));
});

import {axialBar,transport} from '../web/field-solvers.mjs';
test('transport grid refinement, flux conservation and flow reversal',()=>{
  for (const u of [3,-3]) for(const scheme of ['central','upwind']) {
    const r=transport(80,1,u,1,scheme), coarse=transport(40,1,u,1,scheme);
    assert.ok(r.residual<1e-12);
    assert.ok(coarse.error/r.error>(scheme==='central'?3.7:1.85));
  }
  assert.throws(()=>transport(10,1,100,0.1,'central'));
});
test('bar nodal exactness, support force and distributed loading',()=>{
  const r=axialBar(20,2,200e9,0.001,500,1000);
  assert.ok(r.error<1e-14 && r.residual<1e-9 && Math.abs(r.reaction+2000)<1e-9);
  assert.ok(Math.abs(r.y.at(-1)-(1000*2+500*4/2)/(200e9*0.001))<1e-14);
});

import './vibrations.test.mjs';

import './modal.test.mjs';

import './mdof.test.mjs';

import './continuous-vibrations.test.mjs';

import './control.test.mjs';\n\nimport './state-space.test.mjs';\n