import test from 'node:test';
import assert from 'node:assert/strict';
import {modes,free_response,harmonic_response} from '../web/modal.mjs';
const near=(a,b,t=1e-9)=>assert.ok(Math.abs(a-b)<=t*(1+Math.abs(b)),`${a} != ${b}`);
test('analytic modes, rigid body drift, static response and invalid inputs',()=>{
 const a=modes(1,1,1,2,1);near(a.eigenvalues[0],1);near(a.eigenvalues[1],5);
 assert.deepEqual(modes(1,1,1,0,1).eigenvalues,[1,1]);
 free_response(1,1,0,2,0,[1,1],[2,2],3).displacement.forEach(x=>near(x,7));
 harmonic_response(1,1,4,0,9,0,[8,9]).real.forEach((v,i)=>near(v,[2,1][i]));
 assert.throws(()=>harmonic_response(1,1,4,0,9,2,[1,0]));
 assert.throws(()=>modes(1,0,1,1,1));assert.throws(()=>modes(1,1,1,-1,1));
});
test('seeded modal orthogonality, eigen residual, energy and complex equilibrium',()=>{
 let seed=812;const rand=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed/4294967296;};
 for(let j=0;j<300;j++){
 const args=Array.from({length:5},()=>10**(4*rand()-2)),[m1,m2,k1,kc,k2]=args,r=modes(...args),[u,v]=r.modes;
 near(u[0]*m1*u[0]+u[1]*m2*u[1],1);near(v[0]*m1*v[0]+v[1]*m2*v[1],1);near(u[0]*m1*v[0]+u[1]*m2*v[1],0);
 for(let i=0;i<2;i++){const p=r.modes[i],l=r.eigenvalues[i];near((k1+kc)*p[0]-kc*p[1],m1*l*p[0]);near((k2+kc)*p[1]-kc*p[0],m2*l*p[1]);}
 const x=[rand(),rand()],y=[rand(),rand()],t=rand(),z=free_response(...args,x,y,t),E=(x,v)=>.5*(m1*v[0]**2+m2*v[1]**2+k1*x[0]**2+k2*x[1]**2+kc*(x[0]-x[1])**2);
 near(E(z.displacement,z.velocity),E(x,y));
 const w=.1+10*rand(),a=.2,b=.01,F=[rand(),rand()],H=harmonic_response(...args,w,F,a,b);
 for(let i=0;i<2;i++){const m=i?m2:m1,k=(i?k2:k1)+kc,D=k-w*w*m,C=w*(a*m+b*k),off=-kc,ci=-w*b*kc,l=1-i;
 near(D*H.real[i]+off*H.real[l]-C*H.imag[i]-ci*H.imag[l],F[i]);near(D*H.imag[i]+off*H.imag[l]+C*H.real[i]+ci*H.real[l],0);}
 }
});
