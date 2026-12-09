import test from 'node:test';
import assert from 'node:assert/strict';
import {continuous_modes} from '../web/continuous-vibrations.mjs';
const near=(a,b,t=1e-9)=>assert.ok(Math.abs(a-b)<=t*(1+Math.abs(b)),`${a} != ${b}`);
test('taut string, axial rod and torsional shaft wave speeds',()=>{
 const s=continuous_modes({kind:'string',length:1,tension:100,linear_density:1,count:3});
 near(s.wave_speed_m_per_s,10);near(s.modes[0].omega_rad_s,10*Math.PI);near(s.modes[1].omega_rad_s,20*Math.PI);
 const sf=continuous_modes({kind:'string',length:2,tension:100,linear_density:1,boundary:'fixed-free'});
 near(sf.modes[0].dimensionless_root,Math.PI/2);near(sf.modes[0].shape_samples.at(-1).amplitude,1);
 const r=continuous_modes({kind:'rod',length:2,youngs_modulus:200e9,density:8000,boundary:'fixed-free'});
 near(r.wave_speed_m_per_s,5000);near(r.modes[0].omega_rad_s,5000*Math.PI/4);
 const rf=continuous_modes({kind:'rod',length:2,youngs_modulus:200e9,density:8000,boundary:'free-free',count:2});
 assert.equal(rf.modes[0].rigid_body,true);near(rf.modes[0].frequency_hz,0);near(rf.modes[1].omega_rad_s,5000*Math.PI/2);
 const sh=continuous_modes({kind:'shaft',length:1,shear_modulus:80e9,density:8000,boundary:'fixed-fixed'});
 near(sh.wave_speed_m_per_s,Math.sqrt(10e6));near(sh.modes[0].omega_rad_s,Math.PI*Math.sqrt(10e6));
});
test('Euler-Bernoulli beam roots and boundary-condition modes',()=>{
 const base={kind:'beam',length:2,count:3,youngs_modulus:200e9,density:7800,area:.001,second_moment:1e-6};
 const scale=Math.sqrt(base.youngs_modulus*base.second_moment/(base.density*base.area));
 const ss=continuous_modes({...base,boundary:'simply-supported'});near(ss.modes[0].dimensionless_root,Math.PI);near(ss.modes[0].omega_rad_s,Math.PI**2*scale/4);near(ss.modes[0].shape_samples[0].amplitude,0);near(ss.modes[0].shape_samples.at(-1).amplitude,0);
 const cant=continuous_modes({...base,boundary:'cantilever'});near(cant.modes[0].dimensionless_root,1.875104068711961);near(cant.modes[0].omega_rad_s,1.875104068711961**2*scale/4);near(cant.modes[0].shape_samples[0].amplitude,0);
 const ff=continuous_modes({...base,boundary:'fixed-fixed'});near(ff.modes[0].dimensionless_root,4.730040744862704);near(ff.modes[0].shape_samples.at(-1).amplitude,0);
 const free=continuous_modes({...base,boundary:'free-free'});assert.equal(free.modes.length,5);assert.equal(free.modes[0].family,'rigid-body');assert.equal(free.modes[1].family,'rigid-body');near(free.modes[2].dimensionless_root,4.730040744862704);
});
test('invalid material, geometry and boundary data are rejected',()=>{
 assert.throws(()=>continuous_modes({kind:'string',length:1,tension:0,linear_density:1}));
 assert.throws(()=>continuous_modes({kind:'rod',length:1,youngs_modulus:1,density:-1}));
 assert.throws(()=>continuous_modes({kind:'beam',length:1,youngs_modulus:1,density:1,area:1,second_moment:1,boundary:'fixed-free'}));
 assert.throws(()=>continuous_modes({kind:'shaft',length:1,shear_modulus:1,density:1,count:9}));
});
