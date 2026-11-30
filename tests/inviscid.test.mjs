import test from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';import * as m from '../web/inviscid.mjs';
const c=JSON.parse(readFileSync(new URL('./inviscid_cases.json',import.meta.url)));
function close(a,b){if(typeof b==='object'){for(const key of Object.keys(b))close(a[key],b[key]);}else assert(Math.abs(a-b)<=1e-10+1e-12*Math.abs(b),a+' != '+b);}
for(const [name,args,expected] of c.scalar)test(name,()=>close(m[name](...args),expected));
for(const v of c.fields)test('potential elements',()=>close(m.potential_flow(...v.args),v.expected));
for(const v of c.cylinders)test('cylinder',()=>close(m.cylinder_flow(...v.args),v.expected));
test('cylinder forces',()=>{let fx=0,fy=0;const n=128,a=2,U=3,G=5,rho=1000;for(let i=0;i<n;i++){const t=(i+.5)*2*Math.PI/n,c=Math.cos(t),s=Math.sin(t),v=m.cylinder_flow(a*c*(1+1e-14),a*s*(1+1e-14),a,U,G),dp=.5*rho*U*U*v.cp;fx-=dp*a*c*2*Math.PI/n;fy-=dp*a*s*2*Math.PI/n;assert(Math.abs(v.u*c+v.v*s)<1e-11);}assert(Math.abs(fx)<1e-8);close(fy,-rho*U*G);});
test('invalid',()=>{for(const fn of [()=>m.bernoulli_pressure(0,0,1,0,2,0),()=>m.torricelli_speed(-1),()=>m.potential_flow(0,0,[0,0],[['source',0,0,1]]),()=>m.cylinder_flow(0,0,1,1)])assert.throws(fn);});
