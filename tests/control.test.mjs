import test from 'node:test';
import assert from 'node:assert/strict';
import * as c from '../web/control.mjs';

const close=(a,b,tol=1e-9)=>assert.ok(Math.abs(a-b)<=tol, `${a} != ${b}`);

test('first-order poles, unit step and frequency response',()=>{
 const g=c.transferFunction([2],[1,2]);
 assert.deepEqual(c.poles(g),[{real:-2,imag:0}]);
 assert.deepEqual(c.zeros(g),[]);
 assert.equal(c.routhHurwitz(g).stability,'stable');
 const r=c.simulateResponse(g,1,.002);
 close(r.output.at(-1),1-Math.exp(-2),2e-10);
 close(c.frequencyResponse(g,0).magnitude,1);
 const f=c.frequencyResponse(g,2);
 close(f.magnitude,1/Math.sqrt(2));close(f.phase_rad,-Math.PI/4);
});

test('second-order complex poles, state-space and step response',()=>{
 const g=c.transferFunction([25],[1,4,25]),p=c.poles(g);
 close(p[0].real,-2);close(p[0].imag,Math.sqrt(21));close(p[1].imag,-Math.sqrt(21));
 assert.deepEqual(c.stateSpace(g),{A:[[0,1],[-25,-4]],B:[0,1],C:[25,0],D:0});
 const y=c.simulateResponse(g,1,.001).output.at(-1);
 const expected=1-Math.exp(-2)*(Math.cos(Math.sqrt(21))+2/Math.sqrt(21)*Math.sin(Math.sqrt(21)));
 close(y,expected,2e-10);
});

test('repeated zeros, direct feedthrough and impulse singular weight',()=>{
 const g=c.transferFunction([1,2,1],[1,2,1]);
 assert.deepEqual(c.zeros(g),[{real:-1,imag:0},{real:-1,imag:0}]);
 assert.equal(g.D,1);
 const r=c.simulateResponse(g,.1,.01,{kind:'impulse'});
 assert.equal(r.impulse_weight,1);close(r.output[0],0);close(r.step_size,.01);
});

test('negative feedback and Routh edge cases',()=>{
 const g=c.transferFunction([1],[1,2,1]),closed=c.negativeFeedback(g,3);
 assert.deepEqual(closed.denominator,[1,2,4]);assert.deepEqual(closed.numerator,[1]);
 assert.equal(c.routhHurwitz(closed).stability,'stable');
 assert.equal(c.routhHurwitz(c.transferFunction([1],[1,0])).stability,'marginal');
 assert.equal(c.routhHurwitz(c.transferFunction([1],[1,-1])).stability,'unstable');
 assert.equal(c.routhHurwitz(c.transferFunction([1],[1,0,4])).stability,'marginal');
 assert.equal(c.routhHurwitz(c.transferFunction([1],[1,-1,4])).stability,'unstable');
});

test('log-frequency sweep and impulse response',()=>{
 const g=c.transferFunction([2],[1,2]),s=c.frequencySweep(g,.1,100,5);
 assert.equal(s.length,5);close(s[0].omega_rad_s,.1);close(s[4].omega_rad_s,100);
 const r=c.simulateResponse(g,1,.001,{kind:'impulse'});
 close(r.output[0],2);close(r.output.at(-1),2*Math.exp(-2),2e-10);
});

test('invalid inputs and bounded workloads',()=>{
 const fns=[
  ()=>c.transferFunction([],[1,1]),()=>c.transferFunction([0,0],[1,1]),
  ()=>c.transferFunction([1,0,0],[1,1]),()=>c.transferFunction([1],[0,0]),
  ()=>c.transferFunction([1],[1]),()=>c.transferFunction([1],[1,1,1,1]),
  ()=>c.frequencyResponse(c.transferFunction([1],[1,0]),0),
  ()=>c.frequencyResponse(c.transferFunction([1],[1,1]),-1),
  ()=>c.frequencySweep(c.transferFunction([1],[1,1]),0,1),
  ()=>c.frequencySweep(c.transferFunction([1],[1,1]),1,2,2001),
  ()=>c.simulateResponse(c.transferFunction([1],[1,1]),1,0),
  ()=>c.simulateResponse(c.transferFunction([1],[1,1]),1,1e-8),
  ()=>c.simulateResponse(c.transferFunction([1],[1,1]),1,.1,{kind:'ramp'}),
  ()=>c.negativeFeedback(c.transferFunction([1],[1,1]),NaN)
 ];
 for(const fn of fns)assert.throws(fn);
});
