const finite=(x,name)=>{if(typeof x!=='number'||!Number.isFinite(x))throw Error(name+' must be finite');return x;};
const positive=(x,name)=>{x=finite(x,name);if(x<=0)throw Error(name+' must be positive');return x;};
const CANT=[1.875104068711961,4.694091132974174,7.854757438237612,10.995540734875467,14.13716839104647,17.27875953208824,20.42035225104125,23.56194490180644];
const CLAMP=[4.730040744862704,7.853204624095838,10.99560783800167,14.137165491257,17.278759657399,20.420352245626,23.56194490204,26.7035375555];
const samples=Array.from({length:41},(_,i)=>i/40);
function beamShape(lambda,x,boundary){
 const ch=Math.cosh(lambda),co=Math.cos(lambda),sh=Math.sinh(lambda),si=Math.sin(lambda);
 if(boundary==='cantilever'){const s=(ch+co)/(sh+si);return Math.cosh(lambda*x)-Math.cos(lambda*x)-s*(Math.sinh(lambda*x)-Math.sin(lambda*x));}
 if(boundary==='fixed-fixed'){const s=(ch-co)/(sh-si);return Math.cosh(lambda*x)-Math.cos(lambda*x)-s*(Math.sinh(lambda*x)-Math.sin(lambda*x));}
 if(boundary==='free-free'){const s=-(ch-co)/(sh-si);return Math.cosh(lambda*x)+Math.cos(lambda*x)+s*(Math.sinh(lambda*x)+Math.sin(lambda*x));}
 return Math.sin(lambda*x);
}
export function continuous_modes(model){
 if(!model||typeof model!=='object'||Array.isArray(model))throw Error('Model must be a JSON object');
 const kind=model.kind,length=positive(model.length,'length');
 const count=model.count===undefined?4:model.count;
 if(!Number.isInteger(count)||count<1||count>8)throw Error('count must be an integer from 1 to 8 elastic modes');
 const boundary=model.boundary??(kind==='beam'?'simply-supported':'fixed-fixed');
 let wave_speed=null,frequency_scale=null,roots=[],modes=[],equation='',description='';
 const add=(index,lambda,shapeFn,rigid=false,harmonic=index)=>{
  const raw=samples.map(shapeFn),peak=Math.max(...raw.map(Math.abs));
  const shape=peak?raw.map(v=>v/peak):raw;
  const omega=rigid?0:(kind==='beam'?lambda*lambda*frequency_scale/(length*length):lambda*wave_speed/length);
  modes.push({index:modes.length,harmonic,family:rigid?'rigid-body':'elastic',rigid_body:rigid,dimensionless_root:lambda,beta_per_m:lambda/length,omega_rad_s:finite(omega,'natural frequency'),frequency_hz:finite(omega/(2*Math.PI),'frequency'),shape_samples:samples.map((x,i)=>({x_over_L:x,amplitude:finite(shape[i],'mode shape')}))});
 };
 if(kind==='string'){
  const tension=positive(model.tension,'tension'),mu=positive(model.linear_density,'linear_density');
  if(!['fixed-fixed','fixed-free'].includes(boundary))throw Error('String boundary must be fixed-fixed or fixed-free');
  wave_speed=Math.sqrt(tension/mu);equation='mu*y_tt = T*y_xx';description='Uniform taut string; small transverse motion, constant tension and linear density.';
  for(let n=1;n<=count;n++){const lambda=boundary==='fixed-fixed'?n*Math.PI:(n-.5)*Math.PI;add(n,lambda,x=>Math.sin(lambda*x),false,n);}
 }else if(kind==='rod'||kind==='shaft'){
  const density=positive(model.density,'density');
  if(!['fixed-fixed','fixed-free','free-free'].includes(boundary))throw Error('Rod/shaft boundary must be fixed-fixed, fixed-free or free-free');
  if(kind==='rod'){const E=positive(model.youngs_modulus,'youngs_modulus');wave_speed=Math.sqrt(E/density);equation='rho*A*u_tt = E*A*u_xx';description='Uniform prismatic elastic rod; linear longitudinal motion, constant E, area and density.';}
  else{const G=positive(model.shear_modulus,'shear_modulus');wave_speed=Math.sqrt(G/density);equation='rho*J*theta_tt = G*J*theta_xx';description='Uniform circular shaft in Saint-Venant torsion; constant G, polar second moment and density.';}
  if(boundary==='free-free')add(0,0,x=>1,true,'rigid translation/rotation');
  for(let n=1;n<=count;n++){const lambda=boundary==='fixed-free'?(n-.5)*Math.PI:n*Math.PI;add(n,lambda,x=>boundary==='free-free'?Math.cos(lambda*x):Math.sin(lambda*x),false,n);}
 }else if(kind==='beam'){
  const E=positive(model.youngs_modulus,'youngs_modulus'),rho=positive(model.density,'density'),A=positive(model.area,'area'),I=positive(model.second_moment,'second_moment');
  if(!['simply-supported','cantilever','fixed-fixed','free-free'].includes(boundary))throw Error('Beam boundary must be simply-supported, cantilever, fixed-fixed or free-free');
  frequency_scale=Math.sqrt(E*I/(rho*A));
  equation='rho*A*y_tt + E*I*y_xxxx = 0';description='Uniform slender Euler-Bernoulli beam; small deflection, no shear deformation or rotary inertia.';
  if(boundary==='free-free'){add(0,0,x=>1,true,'rigid translation');add(1,0,x=>x,true,'rigid rotation');}
  for(let n=1;n<=count;n++){
   const lambda=boundary==='simply-supported'?n*Math.PI:boundary==='cantilever'?CANT[n-1]:CLAMP[n-1];
   add(n,lambda,x=>beamShape(lambda,x,boundary),false,n);
  }
 }else throw Error('kind must be string, rod, shaft or beam');
 return {kind,boundary,length,count_elastic_modes:count,wave_speed_m_per_s:wave_speed,beam_frequency_scale_m2_per_s:frequency_scale,equation,description,assumptions:['Uniform, prismatic, linear-elastic member with constant properties.','Small-amplitude free vibration; no damping, forcing, attachments or distributed foundation.','Euler-Bernoulli beam model neglects shear deformation and rotary inertia.','Frequencies are natural frequencies in rad/s and Hz; mode-shape sign and scale are arbitrary.'],modes};
}
