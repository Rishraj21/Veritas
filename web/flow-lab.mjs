// Browser-local SI calculations. Each field lists its label, default and domain.
const pos = (label, value) => [label, value, 'positive'];
const nonneg = (label, value) => [label, value, 'nonnegative'];
const signed = (label, value) => [label, value, 'signed'];
const rho = pos('Fluid density (kg/m³)', 1000);
const mu = pos('Dynamic viscosity (Pa·s)', 0.001);
const gravity = pos('Gravity (m/s²)', 9.81);
const speed = nonneg('Speed (m/s)', 2);
const gamma = pos('Specific heat ratio', 1.4);
const depth = pos('Depth (m)', 1);
const width = pos('Bottom width (m)', 3);
const slope = nonneg('Energy slope (m/m)', 0.001);
const roughness = pos('Manning n (s/m⅓)', 0.025);
const unitFlow = nonneg('Discharge per width (m²/s)', 4);
const gap = pos('Plate separation (m)', 0.02);
const position = nonneg('Distance from stationary plate (m)', 0.01);

function boundedRoot(residual, low, high, xtol, ftol) {
  let left = residual(low);
  const right = residual(high);
  if (left === 0) return [low, 0, 0];
  if (right === 0) return [high, 0, 0];
  if (!Number.isFinite(left) || !Number.isFinite(right) || Math.sign(left) === Math.sign(right))
    throw Error('Requested solution is outside the model bracket');
  for (let i = 1; i <= 200; i++) {
    const mid = low/2 + high/2;
    const value = residual(mid);
    if (!Number.isFinite(value)) throw Error('Nonfinite root residual');
    if (value === 0 || ((high-low)/2 <= xtol && Math.abs(value) <= ftol))
      return [mid, Math.abs(value), i];
    if (mid === low || mid === high) break;
    if (Math.sign(value) === Math.sign(left)) { low = mid; left = value; }
    else high = mid;
  }
  throw Error('Root iteration did not converge');
}

function darcy(re, rough) {
  if (rough > 0.05) throw Error('Relative roughness exceeds 0.05');
  if (re < 2300) return [64/re, 0, 0];
  if (re < 4000 || re > 1e8) throw Error('Turbulent model requires 4000 ≤ Re ≤ 1e8');
  const [x, residual, iterations] = boundedRoot(
    x => x + 2*Math.log10(rough/3.7 + 2.51*x/re), 1, 32, 1e-12, 2e-12);
  return [1/(x*x), residual, iterations];
}

function manning(b, y, s, n) {
  const area = b*y;
  return area * (area/(b+2*y))**(2/3) * Math.sqrt(s)/n;
}

function heatRatio(g) {
  if (g <= 1) throw Error('Specific heat ratio must exceed one');
  return g;
}

function logArea(m, g) {
  return -Math.log(m) + (g+1)/(2*(g-1))*Math.log1p((g-1)/(g+1)*(m-1)*(m+1));
}

function areaMach(area, g, subsonic) {
  heatRatio(g);
  if (area < 1) throw Error('A/A* must be at least one');
  if (area === 1) return [1, 0, 0];
  const [low, high] = subsonic ? [Math.log(1e-8), 0] : [0, Math.log(50)];
  const [logM, residual, iterations] = boundedRoot(
    x => logArea(Math.exp(x), g) - Math.log(area), low, high, 1e-13, 1e-11);
  return [Math.exp(logM), residual, iterations];
}

const specs = [
  ['pipe_profile', 'Internal flow', 'Circular pipe profile', 'Fully developed laminar Newtonian flow, no slip. Positive pressure drop acts downstream.',
    [signed('Inlet minus outlet pressure (Pa)', 10), pos('Radius (m)', 0.005), mu, pos('Pipe length (m)', 1), nonneg('Radial position (m)', 0)],
    ['Velocity (m/s)', 'Mean velocity (m/s)', 'Discharge (m³/s)', 'Fluid shear stress at wall (Pa)'],
    (dp, r, viscosity, l, x) => {
      if (x > r) throw Error('Position must lie inside the pipe');
      const mean = dp/l/viscosity*r*r/8;
      return [2*mean*(1-x/r)*(1+x/r), mean, Math.PI*r*r*mean, -dp*r/(2*l)];
    }],
  ['couette_flow', 'Internal flow', 'Plane Couette flow', 'Stationary lower plate, moving upper plate, zero pressure gradient.',
    [signed('Upper wall speed (m/s)', 1), gap, position], ['Velocity (m/s)'], (u,h,y) => {
      if (y > h) throw Error('Position exceeds plate separation');
      return [u*(y/h)];
    }],
  ['plane_poiseuille', 'Internal flow', 'Plane Poiseuille flow', 'Stationary parallel plates and constant pressure gradient.',
    [signed('Driving gradient −dp/dx (Pa/m)', 2), gap, mu, position], ['Velocity (m/s)'], (g,h,v,y) => {
      if (y > h) throw Error('Position exceeds plate separation');
      return [g/v*y*(h-y)/2];
    }],
  ['darcy_factor', 'Pipe systems', 'Darcy friction factor', 'Circular pipe. Laminar below Re 2300. Colebrook for Re 4000–10⁸ and relative roughness up to 0.05.',
    [pos('Reynolds number', 100000), nonneg('Relative roughness ε/D', 0.001)],
    ['Darcy factor', 'Absolute Colebrook residual', 'Iterations'], darcy],
  ['pipe_losses', 'Pipe systems', 'Major and minor head losses', 'Single velocity reference for all supplied minor-loss coefficients. Use the Darcy friction factor.',
    [speed, nonneg('Pipe length (m)', 10), pos('Diameter (m)', 0.1), nonneg('Darcy factor', 0.02), nonneg('Total minor-loss coefficient', 1), gravity],
    ['Major (m)', 'Minor (m)', 'Total (m)'], (u,l,d,f,k,g) => {
      const hv = u*u/(2*g), major = f*l/d*hv, minor = k*hv;
      return [major, minor, major+minor];
    }],
  ['pitot_speed', 'Measurement', 'Pitot speed', 'Incompressible ideal stagnation measurement at the same elevation.',
    [nonneg('Stagnation minus static pressure (Pa)', 2000), rho], ['Speed (m/s)'], (p,r) => [Math.sqrt(2*p/r)]],
  ['differential_meter', 'Measurement', 'Differential-pressure flowmeter', 'Horizontal incompressible meter. Supply the discharge coefficient from calibration at the operating condition.',
    [nonneg('Upstream minus throat pressure (Pa)', 1000), rho, pos('Upstream diameter (m)', 0.1), pos('Throat diameter (m)', 0.05), pos('Discharge coefficient', 0.98)],
    ['Discharge (m³/s)'], (p,r,d,t,c) => {
      if (t >= d) throw Error('Throat must be smaller than upstream diameter');
      const beta=t/d;
      return [c*Math.PI*t*t/4*Math.sqrt(2*p/r)/Math.sqrt((d-t)/d*(1+beta)*(1+beta*beta))];
    }],
  ['force_from_coefficient', 'External flow', 'Lift or drag from a coefficient', 'Use the reference area, axis and coefficient from the same convention.',
    [rho, speed, pos('Reference area (m²)', 1), signed('Force coefficient', 0.5)], ['Signed force (N)'], (r,u,a,c) => [r*u*u*a*c/2]],
  ['stokes_settling', 'External flow', 'Sphere settling or rising', 'Isolated rigid sphere in quiescent Newtonian fluid. Downward is positive. Requires predicted Re ≤ 0.1.',
    [pos('Particle density (kg/m³)', 1200), rho, pos('Diameter (m)', 0.00001), mu, gravity], ['Terminal speed (m/s)', 'Particle Reynolds number'],
    (p,r,d,v,g) => {
      const u=(p-r)*g*d*d/(18*v), re=r*Math.abs(u)*d/v;
      if (re > 0.1) throw Error('Predicted Reynolds number exceeds 0.1');
      return [u,re];
    }],
  ['blasius_plate', 'External flow', 'Laminar flat-plate layer', 'Smooth plate, laminar flow and zero pressure gradient. Selected operating range 10⁴ ≤ Reₓ ≤ 5×10⁵.',
    [pos('Freestream speed (m/s)', 1), pos('Distance x (m)', 0.1), pos('Kinematic viscosity (m²/s)', 0.000001)],
    ['Reynolds number', 'Local skin friction', 'Average skin friction', 'Displacement thickness (m)', 'Momentum thickness (m)'],
    (u,x,v) => {
      const re=u*x/v, root=Math.sqrt(re);
      if (re < 1e4 || re > 5e5) throw Error('Reynolds number outside the selected laminar range');
      return [re,0.664/root,1.328/root,1.7208*x/root,0.6641*x/root];
    }],
  ['machine_power', 'Machines', 'Hydraulic and shaft power', 'Compare a pump and a turbine at the specified head, discharge and efficiency.',
    [rho, nonneg('Discharge (m³/s)', 0.1), nonneg('Head (m)', 10), pos('Efficiency (fraction)', 0.8), gravity],
    ['Hydraulic power (W)', 'Pump shaft input (W)', 'Turbine shaft output (W)'], (r,q,h,e,g) => {
      if (e > 1) throw Error('Efficiency must be at most one');
      const power=r*q*g*h;
      return [power,power/e,power*e];
    }],
  ['affinity_ratio', 'Machines', 'Pump affinity ratios', 'Same impeller diameter and fluid, similar operating points and constant efficiency.',
    [pos('New / original shaft speed', 0.8)], ['Discharge ratio','Head ratio','Power ratio'], k => [k,k*k,k**3]],
  ['euler_work', 'Machines', 'Euler specific work', 'Swirl is signed along the rotation direction. Positive work is into the fluid.',
    [nonneg('Inlet blade speed (m/s)', 10), signed('Inlet swirl (m/s)', 0), nonneg('Outlet blade speed (m/s)', 20), signed('Outlet swirl (m/s)', 12)],
    ['Specific work (J/kg)'], (u1,v1,u2,v2) => [u2*v2-u1*v1]],
  ['operating_point', 'Machines', 'Pump and system intersection', 'Pump H = H₀ − Kp Q² and system H = Hs + Ks Q². Use supplied coefficients over their known flow range.',
    [nonneg('Shutoff head (m)', 20), nonneg('Pump coefficient (s²/m⁵)', 100), signed('System static head (m)', 8), nonneg('System coefficient (s²/m⁵)', 200)],
    ['Discharge (m³/s)', 'Operating head (m)'], (h,p,s,k) => {
      if (h < s || p+k === 0) throw Error('No unique forward-flow operating point');
      const q=Math.sqrt((h-s)/(p+k));
      return [q,s+k*q*q];
    }],
  ['manning_flow', 'Open channels', 'Manning discharge', 'Uniform flow in a straight prismatic rectangular channel, SI units.',
    [width, nonneg('Depth (m)', 1), slope, roughness], ['Discharge (m³/s)'], (...args) => [manning(...args)]],
  ['normal_depth', 'Open channels', 'Normal depth', 'Rectangular channel. Choose a maximum depth that brackets the requested discharge.',
    [pos('Discharge (m³/s)', 2), width, pos('Energy slope', 0.001), roughness, pos('Maximum search depth (m)', 5)],
    ['Depth (m)', 'Relative discharge residual', 'Iterations'], (q,b,s,n,limit) =>
      boundedRoot(y => manning(b,y,s,n)/q-1, 0,limit,1e-12*limit,1e-11)],
  ['rectangular_channel', 'Open channels', 'Specific energy and critical depth', 'Uniform velocity across a rectangular section, hydrostatic pressure.',
    [unitFlow,depth,gravity], ['Froude number','Specific energy (m)','Critical depth (m)'], (q,y,g) => {
      const v=q/y;
      return [v/Math.sqrt(g*y),y+v*v/(2*g),Math.cbrt(q*q/g)];
    }],
  ['jump_depth', 'Open channels', 'Hydraulic jump', 'Horizontal rectangular channel, hydrostatic end sections, negligible bed shear across the jump.',
    [unitFlow,depth,gravity], ['Sequent depth (m)'], (q,y,g) => {
      const fr=q/y/Math.sqrt(g*y);
      if (fr <= 1) throw Error('Upstream flow must be supercritical');
      return [y*(Math.hypot(1,Math.sqrt(8)*fr)-1)/2];
    }],
  ['isentropic', 'Gas dynamics', 'Isentropic static-to-total ratios', 'Calorically perfect gas. Supply local Mach number.',
    [nonneg('Mach number', 2), gamma], ['T/T₀','p/p₀','ρ/ρ₀'], (m,g) => {
      heatRatio(g);
      const t=-Math.log1p((g-1)*m*m/2);
      return [Math.exp(t),Math.exp(g*t/(g-1)),Math.exp(t/(g-1))];
    }],
  ['area_ratio', 'Gas dynamics', 'Isentropic area ratio', 'Steady quasi-one-dimensional flow. The sonic throat defines A*.',
    [pos('Mach number', 2), gamma], ['A/A*'], (m,g) => [Math.exp(logArea(m,heatRatio(g)))]],
  ...['subsonic','supersonic'].map(branch => ['area_mach_'+branch,'Gas dynamics','Mach from area ratio — '+branch,
    'Select the physical branch. Supported Mach range 10⁻⁸ to 50.', [pos('A/A*', 1.6875),gamma],
    ['Mach number','Absolute log-area residual','Iterations'], (a,g) => areaMach(a,g,branch==='subsonic')]),
  ['choked_flux','Gas dynamics','Choked mass flux','Calorically perfect gas at a sonic throat. Supply absolute stagnation conditions.',
    [pos('Total pressure (Pa)',101325),pos('Total temperature (K)',300),pos('Specific gas constant (J/kg/K)',287),gamma],['Mass flux (kg/m²/s)'],
    (p,t,r,g) => {
      heatRatio(g);
      return [p*Math.sqrt(g/r/t)*Math.exp(-(g+1)/(2*(g-1))*Math.log1p((g-1)/2))];
    }],
  ['normal_shock','Gas dynamics','Normal shock','Stationary adiabatic shock in a calorically perfect gas. Ratios are downstream / upstream.',
    [pos('Upstream Mach number',2),gamma],['Downstream Mach','p₂/p₁','ρ₂/ρ₁','T₂/T₁','p₀₂/p₀₁'], (m,g) => {
      heatRatio(g);
      if (m <= 1) throw Error('Upstream Mach must exceed one');
      const p=1+2*g/(g+1)*(m-1)*(m+1), r=(g+1)/(g-1+2/(m*m));
      return [Math.sqrt((1+(g-1)*m*m/2)/(g*m*m-(g-1)/2)),p,r,p/r,Math.exp((g*Math.log(r)-Math.log(p))/(g-1))];
    }],
  ['hydraulic_diameter', 'Internal flow', 'Hydraulic diameter', 'Use the actual wetted perimeter at the section.',
    [pos('Flow area (m²)', 0.1),pos('Wetted perimeter (m)',1)],['Hydraulic diameter (m)'], (a,p) => [4*a/p]],
  ['laminar_pressure_drop','Internal flow','Circular pipe pressure drop','Fully developed, incompressible Newtonian laminar flow in a rigid no-slip pipe.',
    [signed('Discharge (m³/s)',0.000001),pos('Radius (m)',0.005),mu,pos('Length (m)',1)],['Inlet minus outlet pressure (Pa)'],
    (q,r,v,l) => [8*v*l*q/(Math.PI*r**4)]],
  ['rectangular_weir','Measurement','Rectangular sharp-crested weir','Free aerated overfall with negligible approach velocity. Supply effective crest width and a calibrated coefficient.',
    [pos('Effective crest width (m)',1), nonneg('Upstream head above crest (m)',0.3),pos('Discharge coefficient',0.62),gravity],['Discharge (m³/s)'],
    (b,h,c,g) => [2/3*c*b*Math.sqrt(2*g)*h**1.5]],
  ['suction_head','Machines','Available suction head','Use local absolute static pressure at the pump suction datum and vapor pressure at the operating temperature.',
    [nonneg('Absolute suction pressure (Pa)',95000),nonneg('Absolute vapor pressure (Pa)',2300),rho,speed,gravity],['NPSH available (m)'],
    (p,v,r,u,g) => [((p-v)/r+u*u/2)/g]],
  ['gradually_varied_slope','Open channels','Gradually varied depth gradient','Prismatic rectangular channel. Positive bed slope falls downstream. Evaluation stops near critical flow.',
    [nonneg('Discharge (m³/s)',2),width,depth,signed('Bed slope',0.002),roughness,gravity],['Depth gradient dy/dx (m/m)'],
    (q,b,y,s,n,g) => {
      const fr=q/b/y/Math.sqrt(g*y), denominator=(1-fr)*(1+fr);
      if (Math.abs(denominator)<1e-8) throw Error('Flow too close to critical depth');
      return [(s-(q/manning(b,y,1,n))**2)/denominator];
    }],
  ['continuity_2d','Differential balances','Planar mass continuity residual','Local Cartesian field derivatives. Spatial derivatives and velocity components must use the same axes.',
    [rho,signed('u (m/s)',2),signed('v (m/s)',0),signed('∂ρ/∂t (kg/m³/s)',0),signed('∂ρ/∂x (kg/m⁴)',0),
     signed('∂ρ/∂y (kg/m⁴)',0),signed('∂u/∂x (1/s)',1),signed('∂v/∂y (1/s)',-1)],['Continuity residual (kg/m³/s)'],
    (r,u,v,t,x,y,ux,vy) => [t+u*x+v*y+r*(ux+vy)]],
  ['uncertainty_pair', 'Uncertainty', 'Two correlated uncertainty contributions', 'First-order standard uncertainty. Supply signed sensitivities, standard uncertainties and a correlation coefficient.',
    [signed('Sensitivity to input 1',1),nonneg('Standard uncertainty of input 1',3),signed('Sensitivity to input 2',1),nonneg('Standard uncertainty of input 2',4),signed('Correlation coefficient',0)],
    ['Combined standard uncertainty (output units)'], (j1,s1,j2,s2,r) => {
      if (Math.abs(r)>1) throw Error('Correlation must lie in [−1, 1]');
      const a=j1*s1, b=j2*s2;
      return [Math.hypot(a+r*b,b*Math.sqrt((1-r)*(1+r)))];
    }],
];

export const flowModels = specs.map(([id,topic,title,scope,fields,outputs]) => ({id,topic,title,scope,fields,outputs}));
const byId = new Map(specs.map(spec => [spec[0], spec]));
export function evaluateFlow(id, args) {
  const spec=byId.get(id);
  if (!spec || !Array.isArray(args) || args.length !== spec[4].length) throw Error('Unknown model or incorrect input count');
  spec[4].forEach(([label,,domain], i) => {
    const x=args[i];
    if (!Number.isFinite(x) || (domain==='positive' && x<=0) || (domain==='nonnegative' && x<0))
      throw Error(label+' must be '+(domain==='signed'?'finite':domain));
  });
  const result=spec[6](...args);
  if (!result.every(Number.isFinite)) throw Error('Result outside the finite numerical range');
  return result;
}
