import test from 'node:test';
import assert from 'node:assert/strict';
import {analyze,freeResponse,harmonicResponse} from '../web/mdof.mjs';
const near=(a,b,t=1e-8)=>assert.ok(Math.abs(a-b)<=t*(1+Math.abs(b)),`${a} != ${b}`);
test('chain spectrum and rigid drift',()=>{
 const r=analyze([1,1,1],[[2,-1,0],[-1,2,-1],[0,-1,2]]);
 r.eigenvalues.forEach((x,i)=>near(x,[2-Math.SQRT2,2,2+Math.SQRT2][i]));
 freeResponse([1,1],[[1,-1],[-1,1]],[1,1],[2,2],3).displacement.forEach(x=>near(x,7));
 const a=analyze([1,1],[[1,0],[0,1]]);assert.deepEqual(a.eigenvalues,[1,1]);
 assert.throws(()=>analyze([1,0],[[1,0],[0,1]]));
 assert.throws(()=>analyze([1,1],[[1,1],[0,1]]));
 assert.throws(()=>analyze([1,1],[[1,0],[0,-1]]));
 assert.throws(()=>harmonicResponse([1],[[4]],2,[1]));
});
test('120 manufactured eigensystems, energy and harmonic residual',()=>{
 let seed=52;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/2**32;};
 for(let t=0;t<120;t++){
 const n=2+t%15,m=Array.from({length:n},()=>.5+5*rand()),l=Array.from({length:n},()=>.1+20*rand()).sort((a,b)=>a-b),Q=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
 for(let j=0;j<3*n;j++){let p=Math.floor(rand()*n),q=(p+1+Math.floor(rand()*(n-1)))%n,c=Math.cos(j+.3),s=Math.sin(j+.3);for(let i=0;i<n;i++){const u=Q[i][p],v=Q[i][q];Q[i][p]=c*u-s*v;Q[i][q]=s*u+c*v;}}
 const K=Q.map((row,i)=>Q.map((r,j)=>Math.sqrt(m[i]*m[j])*row.reduce((sum,x,k)=>sum+x*l[k]*r[k],0)));
 const r=analyze(m,K);assert.ok(r.scaled_residual<1e-11&&r.orthogonality_error<1e-11);
 r.eigenvalues.forEach((x,i)=>near(x,l[i]));
 const x=m.map(rand),v=m.map(rand),z=freeResponse(m,K,x,v,.7),E=(x,v)=>.5*x.reduce((s,u,i)=>s+m[i]*v[i]**2+u*K[i].reduce((a,k,j)=>a+k*x[j],0),0);
 near(E(z.displacement,z.velocity),E(x,v));
 const w=2,alpha=.2,beta=.01,F=m.map(rand),H=harmonicResponse(m,K,w,F,alpha,beta);
 for(let i=0;i<n;i++){let rr=-F[i],ii=0;for(let j=0;j<n;j++){const D=K[i][j]-(i===j?w*w*m[i]:0),C=w*(beta*K[i][j]+(i===j?alpha*m[i]:0));rr+=D*H.real[j]-C*H.imag[j];ii+=D*H.imag[j]+C*H.real[j];}near(rr,0);near(ii,0);}
 }
});

test('64 DOF fixed-end chain spectrum',()=>{const n=64,K=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?2:Math.abs(i-j)===1?-1:0));const r=analyze(Array(n).fill(1),K);r.eigenvalues.forEach((x,j)=>near(x,2-2*Math.cos((j+1)*Math.PI/(n+1))));assert.ok(r.scaled_residual<1e-11);});
